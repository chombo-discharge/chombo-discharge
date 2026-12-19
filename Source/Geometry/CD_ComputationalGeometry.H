/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ComputationalGeometry.H
 * @brief  Declaration of base class for defining geometries.
 * @author Robert Marskar
 */

#ifndef CD_COMPUTATIONALGEOMETRY_H
#define CD_COMPUTATIONALGEOMETRY_H

// Std includes
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

// EBGeometry includes
#include <EBGeometry.hpp>

// Chombo includes
#include <BaseIF.H>
#include <GeometryService.H>
#include <MFIndexSpace.H>
#include <Box.H>
#include <RealVect.H>
#include <ProblemDomain.H>

// Our includes
#include <CD_Dielectric.H>
#include <CD_EBGeometryIF.H>
#include <CD_Electrode.H>
#include <CD_MultiFluidIndexSpace.H>
#include <CD_RealBox.H>
#include <CD_Options.H>
// Chombo's own namespace, which HDF5Handle lives in whether or not HDF5 is used
#include <NamespaceHeader.H>
class HDF5Handle;
#include <NamespaceFooter.H>

#include <CD_NamespaceHeader.H>

class PolyhedralGeometryShop;

/**
 * @brief The computational geometry: the electrodes and dielectrics, and the generation of the cut cells.
 * @details The geometry is read from the EBGeometry .ebg file named by ComputationalGeometry.file, or is regular
 * (no electrodes or dielectrics) when that key is 'regular'. The file's object must be an overlay whose regions each
 * have a material with a "kind": "electrode", "dielectric" or "gas". Each electrode and dielectric region becomes an
 * electrode or a dielectric whose implicit function is the region's own, so that a region written on top of another
 * covers it. Electrodes and dielectrics are numbered in the order their regions are written. Gas regions are skipped;
 * the gas phase is everything outside the electrode and dielectric regions. The phase functions are those of the
 * electrode and dielectric regions, and of the dielectric regions, each taken as one solid, so that two regions in
 * contact do not put a boundary between them. A file without electrode or dielectric regions gives a regular geometry.
 * The file is 3D; 2D simulations slice it through z = 0. The run stops on any error in the file, with the file, line
 * and column where they are known.
 */
class ComputationalGeometry
{
public:
  /**
   * @brief Branching factor of the spatial index over the boxes of a level.
   */
  static constexpr int K = 4;

  /**
   * @brief Coordinate of a bounding volume of the spatial index.
   */
  using Vec3 = EBGeometry::Vec3T<Real>;

  /**
   * @brief Bounding volume of the spatial index over the boxes of a level.
   */
  using BV = EBGeometry::BoundingVolumes::AABBT<Real>;

  /**
   * @brief Spatial index over the boxes of one level. The primitives are the boxes' indices into that level's
   * list, stored by value, and every bounding volume is the box itself in index space, so a query answers with
   * candidates that the exact box test then filters.
   */
  using BoxTree = EBGeometry::BVH::PackedBVH<Real, int, K>;

  /**
   * @brief Constructor. Reads the class options and, unless geometry.file is 'regular', the file.
   * @details Each param of the file can be set in geometry.params, written as in the file. A name the file does not
   * define stops the run, and so does any param with 'regular'.
   */
  ComputationalGeometry();

  /**
   * @brief The options of the geometry, which form the geometry block of a case.
   * @return The options.
   */
  static const Options&
  options();

  /**
   * @brief The options of a box in geometry.tag_boxes.
   * @return The options.
   */
  static const Options&
  tagBoxOptions();

  /**
   * @brief Destructor
   */
  virtual ~ComputationalGeometry();

  /**
   * @brief Get the depth that geometric tags may refine to in a cell.
   * @details Driver::getGeometryTags() keeps a geometric tag (angle-based, multi-valued, or depth-based) on level
   * lvl only where lvl is less than this depth for the cell, before the tags are grown by Driver.grow_geo_tags. The
   * default reads the boxes of geometry.tag_boxes and tests the cell center against them.
   * Without boxes it permits every depth. With boxes, a cell whose center is inside one or more boxes gets the largest
   * depth among them, and a cell whose center is outside every box gets depth zero, so the grid there stays on the
   * coarsest level. The file's refinement domain limits the depth further: the cell center and each of the cell's
   * corners is mapped to the surface closest to it within the region it is in, and that surface to its group of the
   * refinement domain. The cell takes the smallest max_refine among those groups and the tag boxes' depth; a surface
   * in no group sets no limit, and neither does a file without a refinement domain. The polyhedral generator resolves
   * the geometry no finer than this depth where it splits a box only because the geometric tags refine its surface
   * (Driver.refine_electrodes and Driver.refine_dielectrics); the curvature, edge-crossing and multi-valued rules still
   * resolve the geometry to the EB depth. The other generators resolve the geometry to the EB depth along every
   * surface.
   * @param[in] a_cellCenter Cell center in physical space.
   * @param[in] a_dx         Cell size.
   * @return The number of levels geometric tags may refine to in the cell.
   */
  virtual int
  getMaxGeometricTagDepth(const RealVect& a_cellCenter, const RealVect& a_dx) const;

  /**
   * @brief The names of the surface groups of the domain that chombo-discharge reads (geometry.domain), in order.
   * @return The names; empty if the case names no domain or the domain has no surface groups.
   */
  const std::vector<std::string>&
  getSurfaceGroups() const noexcept;

  /**
   * @brief The surface group of geometry.domain that a point on a surface belongs to.
   * @details The point is mapped to the surface closest to it within the region it is in, and that surface to its
   * group.
   * @param[in] a_point Point in physical space, e.g. the boundary centroid of a cut cell.
   * @return The index of the group in getSurfaceGroups(), or -1 if the surface is in no group or there is no domain.
   */
  int
  getSurfaceGroup(const RealVect& a_point) const;

  /**
   * @brief Get dielectrics
   * @return Dielectrics (m_dielectrics)
   */
  const Vector<Dielectric>&
  getDielectrics() const;

  /**
   * @brief Get electrodes
   * @return Electrodes (m_electrodes)
   */
  const Vector<Electrode>&
  getElectrodes() const;

  /**
   * @brief Get the background gas permittivity
   * @return Background gas permittivity
   */
  Real
  getGasPermittivity() const;

  /**
   * @brief Calls for ComputationalGeometry to use ScanShop rather than Chombo's default geometry generation tool.
   * @param[in] a_beginDomain Coarse domain where ScanShop begins the load balancing recursion process.
   */
  void
  useScanShop(const ProblemDomain& a_beginDomain);

  /**
   * @brief Calls for ComputationalGeometry to use Chombo's geometry generation tool
   */
  void
  useChomboShop();

  /**
   * @brief Generate the geometry with PolyhedralGeometryShop.
   * @details Same topology as the chombo-discharge generator, but the moments are exact
   * integrals of an explicitly reconstructed surface rather than quadratures of the implicit
   * function.
   * @param[in] a_beginDomain Level on which to initiate the load balancing sequence
   */
  void
  usePolyhedralShop(const ProblemDomain& a_beginDomain);

  /**
   * @brief Set dielectrics
   * @param[in] a_dielectrics Dielectris
   */
  void
  setDielectrics(const Vector<Dielectric>& a_dielectrics);

  /**
   * @brief Set electrodes
   * @param[in] a_electrodes Electrodes
   */
  void
  setElectrodes(const Vector<Electrode>& a_electrodes);

  /**
   * @brief Set the background permittivity
   * @param[in] a_eps0 Gas permittivity
   */
  void
  setGasPermittivity(const Real a_eps0);

  /**
   * @brief Get the multifluid index space.
   * @return m_multiFluidIndexSpace
   */
  const RefCountedPtr<MultiFluidIndexSpace>&
  getMfIndexSpace() const;

  /**
   * @brief Get the implicit function used to generate the gas-phase EBIS.
   * @return Gas-phase implicit function.
   */
  const RefCountedPtr<BaseIF>&
  getGasImplicitFunction() const;

  /**
   * @brief Get the implicit function used to generate the solid-phase EBIS.
   * @return Solid-phase implicit function.
   */
  const RefCountedPtr<BaseIF>&
  getSolidImplicitFunction() const;

  /**
   * @brief Get implicit function for the specified phase.
   * @param[in] a_phase Phase identifier.
   * @return Implicit function for the requested phase.
   */
  const RefCountedPtr<BaseIF>&
  getImplicitFunction(const phase::which_phase a_phase) const;

  /**
   * @brief Build the grids the index space is generated over.
   * @details Built before any index space exists, from the implicit functions alone. The start domain is built
   * whole, as is every coarser domain down to the coarsest that can still be coarsened by two; above it the
   * levels are factor-two refinements up to and including the stop domain. Levels are
   * indexed from the coarsest domain; getLevel finds the index of a domain. There is one box hierarchy for both
   * phases, built from both implicit functions together, and every box carries one classification per phase.
   * Without any implicit function every level is one regular box. The tile and super-tile sizes are the
   * class's own, ComputationalGeometry.min_block_size and ComputationalGeometry.max_block_size, read in the
   * constructor.
   * @param[in] a_startDomain  Domain the upward pass starts from.
   * @param[in] a_stopDomain   Finest domain built; a factor-two refinement of a_startDomain some number of times.
   * @param[in] a_electrodeDomain  Domain the geometric tags refine electrode surfaces down to, one of the levels. A box
   * on a coarser level that holds an electrode surface is split.
   * @param[in] a_dielectricDomain Domain the geometric tags refine dielectric surfaces down to, one of the levels. A
   * box on a coarser level that holds a dielectric surface is split.
   * @param[in] a_amrDomains  Domains of the AMR levels, from the coarsest to a_stopDomain, each one of the levels. A
   * box that holds a surface only the geometric tags refine is split where getMaxGeometricTagDepth permits the tags to
   * refine some cut cell of it, read as an AMR level.
   * @param[in] a_probLo       Lower-left corner of the domain.
   * @param[in] a_startDx      Grid spacing on a_startDomain in each direction.
   * @param[in] a_refineAngle  Driver's tag angle, in degrees; boxes split by it unless refine_angle is set.
   * @param[in] a_maxGhostEB   Ghost cells a box is grown by when it is classified. At most half the tile size.
   * @param[in] a_minBlockSize Tile the grids are built with, from AmrMesh.eb_min_block_size.
   * @param[in] a_maxBlockSize Super-tile the boxes are cut to, a whole number of a_minBlockSize, from
   * AmrMesh.eb_max_block_size.
   * @note After writeGraphTo the grids are also written to that file, and the file is kept open for the polyhedral
   * shops until buildGeometries has run. After readGraphFrom they are read from the file instead of built; see
   * readGrids.
   */
  virtual void
  makeGrids(const ProblemDomain&         a_startDomain,
            const ProblemDomain&         a_stopDomain,
            const ProblemDomain&         a_electrodeDomain,
            const ProblemDomain&         a_dielectricDomain,
            const Vector<ProblemDomain>& a_amrDomains,
            const RealVect&              a_probLo,
            const RealVect&              a_startDx,
            const Real                   a_refineAngle,
            const int                    a_maxGhostEB,
            const int                    a_minBlockSize,
            const int                    a_maxBlockSize);

  /**
   * @brief Write the grids, and the polyhedral graph built over them, to a file, once, as makeGrids and buildGeometries
   * build them.
   * @details Makes a new identifier for the file, which getGraphId returns. A checkpoint that records it can be
   * restarted on exactly this geometry with readGraphFrom. Call before makeGrids. Collective.
   * @param[in] a_file The file. One that exists is written over.
   */
  void
  writeGraphTo(const std::string& a_file);

  /**
   * @brief Read the grids, and the polyhedral graph built over them, from a file that writeGraphTo wrote, instead of
   * generating them.
   * @details Call before makeGrids. The run stops if the file's identifier is not a_id. Collective.
   * @param[in] a_file The file.
   * @param[in] a_id   The identifier the file must carry.
   */
  void
  readGraphFrom(const std::string& a_file, const std::string& a_id);

  /**
   * @brief The file the graph is written to or read from.
   * @return The file, empty if there is none.
   */
  const std::string&
  getGraphFile() const noexcept;

  /**
   * @brief The identifier of the graph file.
   * @return The identifier, empty if there is no file.
   */
  const std::string&
  getGraphId() const noexcept;

  /**
   * @brief Whether the graph is read from a file rather than built.
   * @return True after readGraphFrom.
   */
  bool
  readsGraph() const noexcept;

  /**
   * @brief The graph file, open between makeGrids and the end of buildGeometries.
   * @return The open file, or null.
   */
  HDF5Handle*
  getGraphHandle() const noexcept;

  /**
   * @brief Number of levels makeGrids built.
   * @return Number of levels, zero before makeGrids has run.
   */
  int
  getNumGridLevels() const noexcept;

  /**
   * @brief Classify a box on a level from the grids makeGrids built.
   * @details Every level holds boxes, each classified per phase, so the box is regular if every box of the level
   * it meets is regular in the phase, covered if every one is covered, and irregular otherwise -- including when
   * it meets both a regular and a covered box, since the surface must then lie between them. This is the answer
   * for a cell or a box anywhere on a stored level; the cut cells themselves are the polyhedral graph's. A level
   * holds boxes only where the level below refined, so the part of the box under an irregular leaf of a coarser
   * level, and all of it on a level the geometry built no boxes on, is answered by the level below, coarsening
   * the box outward. A coarsest level that does not hold all of the box answers irregular.
   * @param[in] a_box   Box to classify, on the level's index space.
   * @param[in] a_level Level, 0 being the coarsest.
   * @param[in] a_phase Phase.
   * @return Regular, covered or irregular.
   */
  GeometryService::InOut
  classify(const Box& a_box, const int a_level, const phase::which_phase a_phase) const;

  /**
   * @brief Classify a box on any domain at or finer than a level makeGrids built.
   * @details On a stored domain this is classify on that level. On a domain finer than every stored level -- a
   * simulation level above the stop domain, which the geometry does not describe -- the box is coarsened onto the
   * finest stored level and classified there: the coarsening of a box is met by every box the box itself would
   * meet, so a regular or covered answer holds at the finer spacing, and irregular is the conservative answer it
   * always is. The domain must be a refinement by powers of two of a stored one.
   * @param[in] a_box    Box to classify, on a_domain's index space.
   * @param[in] a_domain Domain the box lives on.
   * @param[in] a_phase  Phase.
   * @return Regular, covered or irregular.
   */
  GeometryService::InOut
  classify(const Box& a_box, const ProblemDomain& a_domain, const phase::which_phase a_phase) const;

  /**
   * @brief Which level describes each part of a box, and through which of its cut tiles.
   * @details A cell of a tiled level is owned by that level when one of the level's cut tiles holds it and none of the
   * next level's does: the polyhedral graph of that level builds it, and no other level does. The owned cells of all
   * levels partition the tiled region. For every tiled level this maps the box onto the level -- coarsened outward
   * onto a coarser one, refined onto a finer one -- and returns the parts of it the level owns, tile by tile. A cell
   * of the box that no tile of any level holds is in no piece; classify answers what it is.
   *
   * The box may live on a level finer than every stored one, which is then a refinement by two per level of the
   * finest stored domain, and every piece comes from a coarser level.
   * @param[out] a_pieces One list per stored level of (index into getCutTiles(level), region on that level) pairs:
   * the tile, and a box of cells of the tile that the level owns and the mapped box meets. A tile the next level
   * holds part of gives several. Empty on a level with no tiles, or that the box does not reach.
   * @param[in]  a_box    Box on level a_level.
   * @param[in]  a_level  Level of the box, 0 being the coarsest; past the finest stored level for a finer domain.
   */
  void
  ownedPieces(std::vector<std::vector<std::pair<int, Box>>>& a_pieces, const Box& a_box, const int a_level) const;

  /**
   * @brief The cells of one cut tile that its level owns: the tile less what the next level's tiles hold.
   * @details The rule ownedPieces applies to the part of a tile a box meets, applied to the whole tile.
   * @param[out] a_owned Boxes of the owned cells, disjoint; the tile itself where the next level holds none of it.
   * @param[in]  a_tile  One of getCutTiles(a_level).
   * @param[in]  a_level Level of the tile.
   */
  void
  ownedPart(Vector<Box>& a_owned, const Box& a_tile, const int a_level) const;

  /**
   * @brief Check ownedPieces on a box against a cell-by-cell reading of the tiles.
   * @details Every cell of every tiled level that the mapped box meets is looked up on its own: owned if a tile of
   * the level holds it and no tile of the next level holds any of its children. The pieces must cover exactly the
   * owned cells, each once. A disagreement is reported and stops the run.
   * @param[in] a_box   Box on level a_level.
   * @param[in] a_level Level of the box, as ownedPieces takes it.
   */
  void
  checkOwnedPieces(const Box& a_box, const int a_level) const;

  /**
   * @brief Level of the start domain. Every level at or below it is whole; the cut tiles begin above it.
   * @return The start level, 0 being the coarsest.
   */
  int
  getStartLevel() const noexcept;

  /**
   * @brief The width, in cells, by which every box is grown before it is classified.
   * @details A box classified regular or covered has no cut cell within this many cells of it.
   * @return The EB ghost width given to makeGrids or buildGeometries.
   */
  int
  getMaxGhostEB() const noexcept;

  /**
   * @brief The edge of a tile, in cells of its own level.
   * @details Every cut tile is a whole number of such blocks, and so is every hole a leaf leaves in a finer level.
   * @return The tile edge.
   */
  int
  getMinBlockSize() const noexcept;

  /**
   * @brief Level of a domain among the levels makeGrids built.
   * @param[in] a_domain Domain to look up.
   * @return Its level, 0 being the coarsest, or -1 if there is no such level.
   */
  int
  getLevel(const ProblemDomain& a_domain) const noexcept;

  /**
   * @brief Boxes of one classification for a phase on a level.
   * @param[in] a_phase Phase.
   * @param[in] a_level Level, 0 being the coarsest.
   * @param[in] a_type  Regular, covered or irregular.
   * @return The boxes.
   */
  Vector<Box>
  getBoxes(const phase::which_phase a_phase, const int a_level, const GeometryService::InOut a_type) const noexcept;

  /**
   * @brief Every box on a level, both phases' boxes being the same.
   * @param[in] a_level Level, 0 being the coarsest.
   * @return The boxes.
   */
  const Vector<Box>&
  getBoxes(const int a_level) const noexcept;

  /**
   * @brief The cut tiles on a level: the boxes of the level that carry cut cells or nest the level above, on which the
   * level's graph is built. On the start level, its boxes irregular in either phase; empty below it.
   * @param[in] a_level Level, 0 being the coarsest.
   * @return The cut tiles.
   */
  const Vector<Box>&
  getCutTiles(const int a_level) const noexcept;

  /**
   * @brief The boxes that split in the upward pass on a level, with why: 1 a pair inside the box, 2 a pair reaching
   * into the ring outside it, 3 two surfaces facing each other across the band.
   * @param[out] a_reasons One reason per box, parallel to the returned boxes.
   * @param[in]  a_level   Level, 0 being the coarsest.
   * @return The boxes.
   */
  const Vector<Box>&
  getSplitBoxes(Vector<int>& a_reasons, const int a_level) const noexcept;

  /**
   * @brief Classification of every box on a level for a phase, parallel to getBoxes(level).
   * @param[in] a_phase Phase.
   * @param[in] a_level Level, 0 being the coarsest.
   * @return One classification per box.
   */
  const Vector<GeometryService::InOut>&
  getTypes(const phase::which_phase a_phase, const int a_level) const noexcept;

  /**
   * @brief Domain of a level.
   * @param[in] a_level Level, 0 being the coarsest.
   * @return The domain.
   */
  const ProblemDomain&
  getDomain(const int a_level) const noexcept;

  /**
   * @brief The cut cells of a phase on a domain that this rank holds.
   * @details Read from the polyhedral generator's stored level when it built the phase, and from the phase's index
   * space otherwise. Empty when the phase has none, and with the polyhedral generator when no tile was split down to
   * the level, which then resolves no surface of its own.
   * @param[in] a_phase  Phase.
   * @param[in] a_domain Domain, one of the index space's.
   * @return The cut cells in the boxes this rank holds.
   */
  IntVectSet
  irregCells(const phase::which_phase a_phase, const ProblemDomain& a_domain) const;

  /**
   * @brief A layout of a phase on a domain whose boxes hold every cut cell of the phase there.
   * @details With the polyhedral generator, the boxes of its stored layout of the level that the geometry classifies
   * as irregular in the phase, on the ranks that hold them there, and the index space's irregular grids otherwise.
   * With the polyhedral generator, a level no tile was split down to has an empty layout.
   * The phase must have an index space.
   * @param[in] a_phase  Phase.
   * @param[in] a_domain Domain, one of the index space's.
   * @return The layout.
   */
  DisjointBoxLayout
  irregGrids(const phase::which_phase a_phase, const ProblemDomain& a_domain) const;

  /**
   * @brief Grid spacing of a level in each direction.
   * @param[in] a_level Level, 0 being the coarsest.
   * @return The spacing.
   */
  RealVect
  getDx(const int a_level) const noexcept;

  /**
   * @brief Build geometries and the MFIndexSpace.
   * @param[in] a_finestDomain     Finest domain the geometry is resolved on
   * @param[in] a_finestMeshDomain Finest domain the mesh may refine to, a_finestDomain refined by a power of two. It is
   * finer than a_finestDomain only with the polyhedral generator, whose index space cuts those levels from the finest
   * resolved one.
   * @param[in] a_probLo       Lower-left corner
   * @param[in] a_finestDx     Finest grid resolution in each direction
   * @param[in] a_nCellMax     Patch size
   * @param[in] a_maxGhostEB   Maximum number of EB ghosts that will be encountered.
   * @param[in] a_maxCoarsen   Max coarsenings to run. If = -1 then coarsen all the way down.
   * @details This will build the gas and solid phase domain. The input is the finest-level stuff and you can control
   * the division into boxes as well as the maximum number of coarsenings. The computed domain is (a_probLo, a_probLo +
   * a_box*a_dx)
   */
  virtual void
  buildGeometries(const ProblemDomain& a_finestDomain,
                  const ProblemDomain& a_finestMeshDomain,
                  const RealVect&      a_probLo,
                  const RealVect&      a_finestDx,
                  const int            a_nCellMax,
                  const int            a_maxGhostEB,
                  const int            a_maxCoarsen = -1);

protected:
  /**
   * @brief Threshold for Vof computation
   */
  constexpr static Real s_thresh = 1.E-15;

  /**
   * @brief Whether a cut cell whose body will not close stops the run.
   * @details Loud by choice while the polyhedral generator is being developed: a cell it cannot
   * close is an edge case worth seeing rather than one worth approximating around. No geometry
   * tested has produced one. Not exposed as an option, so that turning it off is a deliberate
   * edit rather than something an input file can do by accident.
   */
  constexpr static bool s_strictGeometry = true;

  /**
   * @brief Which generator to build the geometry with.
   * @details Each enumerator names the class that the geometry is generated with.
   */
  enum class Generator
  {
    GeometryShop,
    ScanShop,
    PolyhedralShop
  };

  /**
   * @brief Generator selected by the user.
   */
  Generator m_generator;

  /**
   * @brief The polyhedral generator of each phase, indexed by phase::which_phase, kept for the run: the index spaces
   * fill every layout from it. Null unless the polyhedral generator built the phase.
   */
  RefCountedPtr<PolyhedralGeometryShop> m_polyhedralShops[2];

  /**
   * @brief Multifluid index spaces
   */
  RefCountedPtr<MultiFluidIndexSpace> m_multifluidIndexSpace;

  /**
   * @brief The gas-phase implicit function (i.e. outside electrodes and dielectrics).
   */
  RefCountedPtr<BaseIF> m_implicitFunctionGas;

  /**
   * @brief The solid-phase implicit function (i.e. the inside of the dielectrics).
   */
  RefCountedPtr<BaseIF> m_implicitFunctionSolid;

  /**
   * @brief List of dielectrics
   */
  Vector<Dielectric> m_dielectrics;

  /**
   * @brief List of electrodes
   */
  Vector<Electrode> m_electrodes;

  /**
   * @brief Pool that the geometries compile their EBGeometry expressions and meshes into.
   * @details Shared with every EBGeometryIF built in it, so that their tapes cannot outlive it. Builds into it must
   * all happen before the geometry is generated, since the generator queries the tapes from several threads;
   * buildImplicitFunctions() freezes it, after which a build into it aborts.
   */
  std::shared_ptr<EBGeometry::Pool> m_ebgPool;

  /**
   * @brief Grid level where we begin using ScanShop
   */
  ProblemDomain m_scanDomain;

  /**
   * @brief Lower-left corner of the domain.
   */
  RealVect m_probLo;

  /**
   * @brief Background permittivity
   */
  Real m_eps0;

  /**
   * @brief The .ebg file the geometry is read from (geometry.file), or 'regular' for none.
   */
  std::string m_file;

  /**
   * @brief Params of the file set by the case (geometry.params), by name.
   */
  Case::Json m_params;

  /**
   * @brief Domain of the file that chombo-discharge reads (geometry.domain), or empty if none is named.
   */
  std::string m_domain;

  /**
   * @brief Gas-phase function from the file: outside the electrode and dielectric regions taken as one solid. Null
   * when the file has no electrode or dielectric regions, or when no file is read.
   */
  RefCountedPtr<BaseIF> m_fileGasFunction;

  /**
   * @brief Solid-phase function from the file: inside the dielectric regions taken as one solid. Null without
   * dielectric regions.
   */
  RefCountedPtr<BaseIF> m_fileSolidFunction;

  /**
   * @brief The implicit functions of the electrodes and then the dielectrics read from the file, in order.
   * @details buildImplicitFunctions() checks the electrodes and dielectrics against them, so that a derived class
   * cannot add or replace solids.
   */
  std::vector<const BaseIF*> m_fileSolids;

  /**
   * @brief The file's refinement domain, which maps a surface to its surface group. Empty when the file has none.
   */
  std::optional<EBGeometry::Domain<Real, EBGeometry::TapeFeature::Weld>> m_refinement;

  /**
   * @brief The max_refine of each surface group of the refinement domain.
   */
  std::vector<int> m_maxRefine;

  /**
   * @brief The domain that chombo-discharge reads (geometry.domain), which maps a surface to its surface group. Empty
   * when the case names no domain.
   */
  std::optional<EBGeometry::Domain<Real, EBGeometry::TapeFeature::Weld>> m_surfaceDomain;

  /**
   * @brief The names of the surface groups of geometry.domain, in order.
   */
  std::vector<std::string> m_surfaceGroups;

  /**
   * @brief Boxes in physical space, each with the depth that geometric tags may refine to inside it.
   * @details Read from geometry.tag_boxes. Empty
   * means geometric tags are not restricted.
   */
  std::vector<std::pair<RealBox, int>> m_tagBoxes;

  /**
   * @brief Angle, in degrees, between neighbouring normals above which an irregular box is split.
   * @details The angle the grids are built or were read with: m_inputRefineAngle if that is set, otherwise the angle
   * the Driver tags with.
   */
  Real m_refineAngle;

  /**
   * @brief Angle, in degrees, the grids are built with, from ComputationalGeometry.refine_angles.
   * @details Optional. Negative, the default, means the grids are built with the angle the Driver tags with,
   * Driver.refine_angles.
   */
  Real m_inputRefineAngle;

  /**
   * @brief Maximum number of ghost cells that we will ever need
   */
  int m_maxGhostEB;

  /**
   * @brief Level of the start domain; every level below it is built whole.
   */
  int m_startLevel;

  /**
   * @brief Level of the stop domain, the finest level.
   */
  int m_stopLevel;

  /**
   * @brief Level the geometric tags refine electrode surfaces down to; a box on a coarser level holding one is split.
   */
  int m_electrodeLevel;

  /**
   * @brief Level the geometric tags refine dielectric surfaces down to; a box on a coarser level holding one is split.
   */
  int m_dielectricLevel;

  /**
   * @brief Level of each AMR domain among the levels makeGrids builds, from the coarsest AMR level to the stop level.
   * @details Turns a depth from getMaxGeometricTagDepth, which counts AMR levels, into a level of the generator.
   */
  Vector<int> m_amrLevels;

  /**
   * @brief Tile size, in cells. ComputationalGeometry.min_block_size, 8 when not given.
   */
  int m_minBlockSize;

  /**
   * @brief Super-tile size, in cells; the size every box makeGrids makes is split to.
   * ComputationalGeometry.max_block_size, 8 when not given.
   */
  int m_maxBlockSize;

  /**
   * @brief Whether makeGrids reports its levels and its timings to pout. ComputationalGeometry.profile.
   */
  bool m_profile;

  /**
   * @brief Whether every member function announces itself in pout. ComputationalGeometry.verbose.
   */
  bool m_verbose;

  /**
   * @brief File the grids and the polyhedral graph are written to or read from, empty for neither.
   */
  std::string m_graphFile;

  /**
   * @brief Identifier of the graph file: made when it is written, required of it when it is read.
   */
  std::string m_graphId;

  /**
   * @brief Whether the grids and the graph are read from m_graphFile rather than written to it.
   */
  bool m_readGraph;

  /**
   * @brief The graph file while the geometry is built into or from it, null otherwise.
   */
  HDF5Handle* m_graphHandle;

  /**
   * @brief Domains of the levels makeGrids builds, coarsest first.
   */
  Vector<ProblemDomain> m_domains;

  /**
   * @brief Grid spacings in each direction of the levels makeGrids builds, coarsest first.
   */
  Vector<RealVect> m_dx;

  /**
   * @brief Cut-cell tiles per level, common to both phases.
   */
  Vector<Vector<Box>> m_cutTiles;

  /**
   * @brief Boxes per level, common to both phases.
   */
  Vector<Vector<Box>> m_boxes;

  /**
   * @brief Spatial index over the boxes of every level, one tree per level, holding the boxes' indices into
   * m_boxes. Null on a level with no boxes, and on every level until buildBoxTrees has run.
   */
  Vector<std::shared_ptr<BoxTree>> m_boxTrees;

  /**
   * @brief Spatial index over the cut tiles of every level, one tree per level, holding the tiles' indices into
   * m_cutTiles. Null on a level with no tiles, and on every level until buildTileTrees has run.
   */
  Vector<std::shared_ptr<BoxTree>> m_tileTrees;

  /**
   * @brief Per level, the number of boxes that split for each SplitReason, and per level the number of tiles that lie
   * in an irregular box (tagged) versus elsewhere (nesting), for the report.
   */
  Vector<Vector<int>> m_splitCounts;

  /**
   * @brief Per level, the boxes that split in the upward pass, and why (SplitReason as an integer), parallel.
   */
  Vector<Vector<Box>> m_splitBoxes;

  /**
   * @brief Per level, the reason each box in m_splitBoxes split.
   */
  Vector<Vector<int>> m_splitReasons;

  /**
   * @brief Gas-phase classification of each box in m_boxes, parallel to it.
   */
  Vector<Vector<GeometryService::InOut>> m_gasTypes;

  /**
   * @brief Solid-phase classification of each box in m_boxes, parallel to it.
   */
  Vector<Vector<GeometryService::InOut>> m_solidTypes;

  /**
   * @brief Report the boxes and tiles of every level to pout.
   */
  void
  reportGrids() const;

  /**
   * @brief Read the .ebg file: the electrodes, the dielectrics, the phase functions and the refinement domain.
   * @param[in] a_file The file, relative to the run directory.
   */
  void
  readFile(const std::string& a_file);

  /**
   * @brief Set the implicit functions of the two phases to the file's, and freeze m_ebgPool.
   * @details Without electrodes or dielectrics the gas phase is everywhere and the solid phase is null. Aborts if the
   * electrodes and dielectrics are not the file's. This is called more than once.
   */
  void
  buildImplicitFunctions();

  /**
   * @brief The per-level classifications of one phase.
   * @param[in] a_phase Phase.
   * @return m_gasTypes or m_solidTypes.
   */
  Vector<Vector<GeometryService::InOut>>&
  types(const phase::which_phase a_phase) noexcept;

  /**
   * @brief The per-level classifications of one phase.
   * @param[in] a_phase Phase.
   * @return m_gasTypes or m_solidTypes.
   */
  const Vector<Vector<GeometryService::InOut>>&
  types(const phase::which_phase a_phase) const noexcept;

  /**
   * @brief Build the grids from the implicit functions, as makeGrids describes.
   * @param[in] a_startDomain      Domain the upward pass starts from.
   * @param[in] a_stopDomain       Finest domain built.
   * @param[in] a_electrodeDomain  Domain the geometric tags refine electrode surfaces down to.
   * @param[in] a_dielectricDomain Domain the geometric tags refine dielectric surfaces down to.
   * @param[in] a_amrDomains       Domains of the AMR levels, from the coarsest to a_stopDomain.
   * @param[in] a_probLo           Lower-left corner of the domain.
   * @param[in] a_startDx          Grid spacing on a_startDomain in each direction.
   * @param[in] a_refineAngle      Angle, in degrees, between neighbouring normals above which a box is split.
   * @param[in] a_maxGhostEB       Ghost cells a box is grown by when it is classified.
   * @param[in] a_minBlockSize     Tile size.
   * @param[in] a_maxBlockSize     Super-tile size.
   */
  void
  generateGrids(const ProblemDomain&         a_startDomain,
                const ProblemDomain&         a_stopDomain,
                const ProblemDomain&         a_electrodeDomain,
                const ProblemDomain&         a_dielectricDomain,
                const Vector<ProblemDomain>& a_amrDomains,
                const RealVect&              a_probLo,
                const RealVect&              a_startDx,
                const Real                   a_refineAngle,
                const int                    a_maxGhostEB,
                const int                    a_minBlockSize,
                const int                    a_maxBlockSize);

  /**
   * @brief Read the grids generateGrids built from the graph file.
   * @details The domains, the lower corner and the grid spacing must be those the file was written with, and the
   * inputs may not ask for more EB ghost cells; the run stops otherwise. The settings the grids were generated with --
   * the refinement angle, the tile sizes, the ghost cells and the levels electrode and
   * dielectric surfaces are resolved to -- are taken from the file, and each one that differs in the inputs is
   * reported. Leaves the file open for buildGeometries. Collective.
   * @param[in] a_startDomain      Domain the upward pass started from.
   * @param[in] a_stopDomain       Finest domain built.
   * @param[in] a_electrodeDomain  Domain the inputs refine electrode surfaces down to.
   * @param[in] a_dielectricDomain Domain the inputs refine dielectric surfaces down to.
   * @param[in] a_probLo           Lower-left corner of the domain.
   * @param[in] a_startDx          Grid spacing on a_startDomain in each direction.
   * @param[in] a_refineAngle      Refinement angle of the inputs.
   * @param[in] a_maxGhostEB       EB ghost cells of the inputs.
   * @param[in] a_minBlockSize     Tile size of the inputs.
   * @param[in] a_maxBlockSize     Super-tile size of the inputs.
   */
  void
  readGrids(const ProblemDomain& a_startDomain,
            const ProblemDomain& a_stopDomain,
            const ProblemDomain& a_electrodeDomain,
            const ProblemDomain& a_dielectricDomain,
            const RealVect&      a_probLo,
            const RealVect&      a_startDx,
            const Real           a_refineAngle,
            const int            a_maxGhostEB,
            const int            a_minBlockSize,
            const int            a_maxBlockSize);

  /**
   * @brief Write the grids, the settings they were generated with and the graph file's identifier to the graph file,
   * and leave it open for buildGeometries. Collective.
   */
  void
  writeGrids();

  /**
   * @brief Close the graph file, if it is open. Collective.
   */
  void
  closeGraphFile();

  /**
   * @brief Set the levels, their domains and grid spacings from the start and stop domains.
   * @param[in] a_startDomain Domain the upward pass starts from.
   * @param[in] a_stopDomain  Finest domain, a factor-two refinement of a_startDomain some number of times.
   * @param[in] a_startDx     Grid spacing on a_startDomain in each direction.
   */
  void
  defineLevels(const ProblemDomain& a_startDomain, const ProblemDomain& a_stopDomain, const RealVect& a_startDx);

  /**
   * @brief Step 0: build and classify the start level.
   * @details Pseudocode:
   *
   *   m_boxes[m_startLevel] = domainSplit(m_domains[m_startLevel], m_maxBlockSize, block factor m_minBlockSize)
   *   classifyBoxes(m_boxes[m_startLevel], m_startLevel) -> m_gasTypes, m_solidTypes on m_startLevel
   */
  void
  buildStartLevel();

  /**
   * @brief Step 1: the upward pass, from the start level to the stop level.
   * @details Pseudocode:
   *
   *   for lvl = m_startLevel .. m_stopLevel - 1:
   *     for each box on lvl that is regular or covered in both phases:
   *       append refine(box, 2) on lvl + 1 with both tags                   -- never a hole beneath these
   *     for the boxes on lvl that are irregular in some phase:
   *       flags = splitFlags(...): exceedsCurvature, then doublyCrossedEdge, then the geometric tag depths,
   *               then fallsApartWhenCut, in any phase where the box is irregular
   *       for each box with a flag: pieces = domainSplit(refine(box, 2), m_maxBlockSize, m_minBlockSize)
   *       classifyBoxes(all pieces, lvl + 1) in both phases, append on lvl + 1
   *       a box without a flag is a leaf: nothing is appended, the region above it is a hole on lvl + 1
   *
   *   The loop always runs to m_stopLevel: once no box splits, the curvature test has nothing to do, but the
   *   boxes that are regular or covered in both phases still refine whole onto every remaining level.
   *
   * The links from each box to its children are handed back for classifyTiles to descend by; they describe
   * the lists as the upward pass leaves them and are stale once decimateBoxes has rewritten a level.
   *
   * @param[out] a_firstChild  Per level and box, the index on the next level of the first child, or -1 for a leaf.
   * @param[out] a_numChildren Per level and box, the number of children: one for a whole refinement, the number
   * of pieces for a split, zero for a leaf.
   */
  void
  buildFinerLevels(Vector<Vector<int>>& a_firstChild, Vector<Vector<int>>& a_numChildren);

  /**
   * @brief Classify a list of boxes in both phases, the work shared between the ranks.
   * @details Rank r classifies every box whose index is r modulo the number of ranks; the answers are
   * combined with one all-reduce, so every rank returns the full lists in the input order.
   * @param[in]  a_boxes      Boxes to classify, identical on every rank.
   * @param[in]  a_level      Level the boxes live on.
   * @param[out] a_gasTypes   Gas-phase classification of each box.
   * @param[out] a_solidTypes Solid-phase classification of each box.
   */
  void
  classifyBoxes(const Vector<Box>&              a_boxes,
                const int                       a_level,
                Vector<GeometryService::InOut>& a_gasTypes,
                Vector<GeometryService::InOut>& a_solidTypes) const;

  /**
   * @brief Whether each box must split, the work shared between the ranks.
   * @details Same distribution as classifyBoxes. A box splits if exceedsCurvature holds in any phase in which
   * the box is irregular; a box irregular in neither phase never splits.
   * @param[in] a_boxes      Boxes to test, identical on every rank.
   * @param[in] a_level      Level the boxes live on.
   * @param[in] a_gasTypes   Gas-phase classification of each box.
   * @param[in] a_solidTypes Solid-phase classification of each box.
   * @return One flag per box, parallel to a_boxes.
   */
  Vector<int>
  splitFlags(const Vector<Box>&                    a_boxes,
             const int                             a_level,
             const Vector<GeometryService::InOut>& a_gasTypes,
             const Vector<GeometryService::InOut>& a_solidTypes) const;

  /**
   * @brief Classify a box of one phase on one level as regular, covered or irregular.
   * @details The box is read at the nodes of grow(a_box, m_maxGhostEB) & domain, which are the nodes the
   * polyhedral shop reconstructs the cells of that region from. The rules are applied in this order:
   *
   * - A phase carrying no implicit function is regular everywhere.
   * - Irregular as soon as two nodes disagree under isFluid, since some cell of the grown region is then cut in
   *   the sense the shop reconstructs cut cells. That is exact whatever the implicit function does away from its
   *   zero set, unlike ScanShop's cell-centre test against half a diagonal, which assumes a distance function and
   *   is defeated by a smooth union growing faster than one.
   * - Regular or covered by the verdict every node shares, on the stop level or where the nearest node value
   *   exceeds a cell width. Nothing finer describes the stop level, so the rule below would cost tiles and buy
   *   nothing there; and a midpoint can only disagree with two agreeing ends if the surface comes within half a
   *   cell of the edge, so a cell width is a conservative distance at which to stop reading. Reading the implicit
   *   function as a distance here is what the scan-based pruning already does, and a function that is not one
   *   must be used with the same caution in both places.
   * - Irregular where the midpoint of some edge of the node lattice disagrees with its two agreeing ends. The
   *   surface then enters and leaves between the nodes, which the level above would see and this one cannot
   *   represent, and a cell of it left on the coarse side of a level boundary could not describe its own face
   *   there. The midpoint is a node of the level above and is read at that level's spacing, since that is the
   *   spacing its snap band is measured against.
   * - Regular if every node is fluid, covered if every node is solid.
   *
   * @param[in] a_box   Box to classify.
   * @param[in] a_level Level the box lives on.
   * @param[in] a_phase Phase whose implicit function is asked.
   * @return The classification.
   */
  GeometryService::InOut
  classifyBox(const Box& a_box, const int a_level, const phase::which_phase a_phase) const;

  /**
   * @brief Why a box split: not at all, a pair of cut cells inside the box turning too sharply, such a pair
   * reaching into the ring one cell outside it, a pair whose normals face each other (two surfaces closer than
   * the band), an edge the level above would cross twice, a cut cell that falls into more than one piece when it is
   * cut to the stop level, or a surface the geometric tags refine below the box's level (Driver.refine_electrodes,
   * Driver.refine_dielectrics).
   * @details Only None against anything else decides whether a box splits. Which of the six reasons it is, is
   * recorded for the split report and for the surface file, and is read by nothing that builds the mesh, so it
   * is a diagnostic rather than a part of the generator.
   */
  enum class SplitReason
  {
    None,
    Interior,
    Ring,
    Medial,
    DoubleCrossing,
    MultiValued,
    Depth
  };

  /**
   * @brief Whether any cut cell of the box, cut into the cells of the stop level, would have a piece of its fluid
   * in more than one part.
   * @details A box that no other rule splits is a leaf, and the finer cells over it are cut from its cells'
   * polyhedra rather than reconstructed from the implicit function. A cell holding one piece of fluid can still
   * have a piece of a child that does not: a sharp fold of the interface fan cuts an octant off from the rest of
   * its child, and that child's own children are then not joined through their faces. The curvature rule does not
   * see this, since the surface the fan approximates may turn very little across the cell.
   *
   * Each cut cell is reconstructed from the implicit function on the level, as exceedsCurvature reconstructs it,
   * and asked CutCellBody::hasMultiValuedChildren at the ratio from this level to the stop level, which asks every
   * body on the way down. Splitting the box reconstructs its cells one level finer, where the fold that caused
   * the failure is no longer there, and those cells are asked again at half the ratio; at the stop level there is
   * nothing left to cut. Levels finer than the stop level are not asked here, since nothing finer is built from
   * the implicit function.
   *
   * A cell whose body does not close is left to the shop, which reports it when it builds the level. A phase
   * without an implicit function never asks for a split.
   * @param[in] a_box   Box to test.
   * @param[in] a_level Level the box lives on, coarser than the stop level.
   * @param[in] a_phase Phase whose implicit function is asked.
   * @return True if some cut cell of the box has a body on the way to the stop level whose fluid is in more than
   * one piece.
   */
  bool
  fallsApartWhenCut(const Box& a_box, const int a_level, const phase::which_phase a_phase) const;

  /**
   * @brief Whether the interface turns by more than m_refineAngle between neighbouring cut cells of a box.
   * @details No index space exists at this point; the cut cells are reconstructed from the implicit function
   * on the level, as the polyhedral shop reconstructs them, and the normal of each is that of its interface
   * polygon. That normal depends on the edge roots alone, so it is a property of the zero set: the implicit
   * function's gradient is not used, because inside a body built by CSG the function is not a distance and
   * its gradient carries the kinks and medial shells of the construction. A phase without an implicit function
   * never asks for a split. Pseudocode:
   *
   *   grown = grow(box, 1) & domain
   *   node values over grown, once per node; edge crossings bisected once and shared
   *   for each cell in grown: if it is cut and closes, n(cell) = polygon normal
   *   for each cut cell in the box and each cut neighbour in its 3^D block:
   *     angle > m_refineAngle: Interior if the neighbour is in the box, Ring if in the grown ring;
   *     normals facing (dot < 0): Medial
   *   the first pair inside the box decides; a ring pair decides only if the box has none of its own
   *
   * Across a sharp edge the angle never shrinks with dx, so edges refine to the stop level. That is intended.
   *
   * @param[in] a_box   Box to test.
   * @param[in] a_level Level the box lives on.
   * @param[in] a_phase Phase whose implicit function is asked.
   * @return The reason the box must be split, or None if it need not be.
   */
  SplitReason
  exceedsCurvature(const Box& a_box, const int a_level, const phase::which_phase a_phase) const;

  /**
   * @brief Whether a box holds a cell cut in exactly one phase, which Driver::getGeometryTags tags as conductor.
   * @details A cell is cut in a phase when that phase's surface crosses it, decided as the polyhedral shop decides it,
   * from the implicit function at the cell's nodes and edges. Without one of the two implicit functions every cut cell
   * is cut in one phase only, and the answer is true. The tags are taken from the finished graph, after the fill rule,
   * so a cell the fill rule covers in one phase is cut in one phase for the tags but in both here.
   * @param[in] a_box   The box, on a_level.
   * @param[in] a_level Level of the box.
   * @return True if some cell of the box is cut in one phase and not the other.
   */
  bool
  holdsConductorCell(const Box& a_box, const int a_level) const;

  /**
   * @brief Whether the geometric tags may refine some cut cell of a box to the next finer level.
   * @details The cells are those of the box grown by the ghost width, as classifyBox reads them. A cell is cut when
   * its corners disagree under isFluid in some phase. The tags may refine it when the depth getMaxGeometricTagDepth
   * gives at its center, as an AMR level, is a level finer than a_level. Stops at the first cell that permits it. A box
   * with no such cell is cut between its corners, and the center of the grown box decides. Every cut cell counts,
   * whichever surface made the box a candidate, so a surface can be resolved finer than its own depth where it shares
   * a box with a surface the tags refine further; never coarser.
   * @param[in] a_box   The box, on a_level.
   * @param[in] a_level Level of the box.
   * @return True if the tags may refine some cut cell of the box beyond a_level.
   */
  bool
  tagsRefineBeyond(const Box& a_box, const int a_level) const;

  /**
   * @brief Whether a cell edge of a box is crossed twice by the surface at the spacing of the level above it.
   * @details The three nodes of an edge at the finer spacing are its two ends and its midpoint. Ends that agree
   * under isFluid with a midpoint that disagrees are a surface that enters and leaves through the edge: the edge
   * carries no crossing at this level and one in each half at the next, so a cell holding it cannot describe its
   * own face once the level above describes the other side of it. Such a box is refined until the crossing is
   * resolved, which is what makes the coarse side of a seam representable; a feature the finest level still does
   * not resolve is left to it, since nothing finer describes it.
   *
   * An end that reads exactly zero is on the surface, and which side of it that end belongs to is not decided at
   * this spacing. The fluid rule breaks the tie toward solid, so an edge reading fluid, solid, zero would read
   * fluid, solid, fluid had the tie gone the other way, which is a pair. Such an end is therefore left open: the
   * ends count as agreeing if any reading of them makes them, and a midpoint that is itself zero decides nothing
   * and is skipped.
   * @param[in] a_box   Box to test.
   * @param[in] a_level Level the box is on.
   * @param[in] a_phase Phase whose implicit function is tested.
   * @return True if some cell edge of the box is crossed twice at the finer spacing.
   */
  bool
  doublyCrossedEdge(const Box& a_box, const int a_level, const phase::which_phase a_phase) const;

  /**
   * @brief Whether a face of a cell toward the level above is pierced at its middle by the surface.
   * @details In three dimensions the middle of a cell face is a node of the level above and of no cell of this
   * level. Four corners that agree under isFluid with a middle that disagrees are a surface that dips through the
   * face and back without crossing any of its edges: the level above sees it, the cell on this side does not. A
   * cell that is regular or covered at its own spacing then has to close against an opening it holds no volume
   * behind, and its body is a film of zero thickness lying in that face. Only the faces toward a cell the level
   * above covers are tested, since a face between two cells of this level is read from the same nodes on both
   * sides. Such a cell is refined, after which the level above describes the volume under the opening.
   *
   * Corners that read exactly zero are left open, as in doublyCrossedEdge: the corners count as agreeing if any
   * reading of them makes them, and a middle that is itself zero decides nothing. In two dimensions the middle of
   * a face is the middle of an edge, which doublyCrossedEdge tests, and this returns false.
   * @param[in] a_cell    Cell to test.
   * @param[in] a_level   Level the cell is on.
   * @param[in] a_phase   Phase whose implicit function is tested.
   * @param[in] a_refined Whether each cell around a_cell is covered by the level above; its box contains every
   * face neighbour of a_cell inside the domain.
   * @return True if some face of a_cell toward a refined neighbour is pierced at its middle.
   */
  bool
  piercedSeamFace(const IntVect&           a_cell,
                  const int                a_level,
                  const phase::which_phase a_phase,
                  const BaseFab<bool>&     a_refined) const;

  /**
   * @brief Step 2: tile the boxes that are irregular in either phase into one properly nested set per level.
   * @details Pseudocode:
   *
   *   for lvl = m_startLevel + 1 .. m_stopLevel:
   *     tags[lvl - 1] = every box on lvl irregular in some phase, coarsened by two
   *                     -- TiledMeshRefine takes tags on the level below the one it tiles
   *   TiledMeshRefine(m_domains[m_startLevel], ratio 2, m_minBlockSize, m_maxBlockSize).regrid(tiles, tags)
   *   m_cutTiles[lvl] = tiles[lvl - m_startLevel] for lvl > m_startLevel; the start level and below are whole and
   *   are not tiled
   *
   * Every box is a super-tile already, so the tags are exact in tile units. The nesting buffer is one tile per
   * level, which is at least m_maxGhostEB when m_minBlockSize >= 2 * m_maxGhostEB. No collar is added: a
   * simulation ghost cell that reaches past the tiles into a hole is the index space's to fill, not carried here.
   */
  void
  makeTiles();

  /**
   * @brief Step 3: place every tile of every level in the boxes and classify it in both phases.
   * @details Pseudocode:
   *
   *   for lvl = m_startLevel + 1 .. m_stopLevel:
   *     for each tile t on lvl (every box is a super-tile or a whole refinement of one, so t lies in at most one):
   *       if t lies in box i:
   *         a_tileHosts[lvl][t] = i
   *         per phase: regular or covered box -> t inherits; irregular box -> classifyBox(t, lvl, phase),
   *                    since the box is conservative and t may be clear of the surface
   *       else (above a leaf, a hole):
   *         a_tileHosts[lvl][t] = -1
   *         per phase: classifyBox(t, lvl, phase) -- a carried tile is generated from the implicit function at
   *                    its own level, so that is the consistent answer
   *
   * Nothing is cut here; the hosts are what decimateBoxes reads. The box a tile lies in is found by descending
   * the child links from the start level, where the box containing a point is lattice arithmetic.
   *
   * @param[out] a_gasTileTypes   Gas-phase classification of each tile, indexed [level][tile].
   * @param[out] a_solidTileTypes Solid-phase classification of each tile, indexed [level][tile].
   * @param[out] a_tileHosts      Index of the box each tile lies in, or -1, indexed [level][tile].
   * @param[in]  a_firstChild     Child links from buildFinerLevels.
   * @param[in]  a_numChildren    Child counts from buildFinerLevels.
   */
  void
  classifyTiles(Vector<Vector<GeometryService::InOut>>& a_gasTileTypes,
                Vector<Vector<GeometryService::InOut>>& a_solidTileTypes,
                Vector<Vector<int>>&                    a_tileHosts,
                const Vector<Vector<int>>&              a_firstChild,
                const Vector<Vector<int>>&              a_numChildren) const;

  /**
   * @brief Boxes per leaf the spatial index over a level's boxes is built with.
   */
  static constexpr int s_treeLeafSize = 8;

  /**
   * @brief Most times the tiles are built: the first build, and one more for every pass that finds a cell the
   * level above would cross twice. The run stops if they are all spent with such a cell still unresolved.
   */
  static constexpr int s_maxTilePasses = 8;

  /**
   * @brief The bounding volume of a box in index space, its cells taken as the unit cubes they are.
   * @param[in] a_box The box.
   * @return Its bounds, [smallEnd, bigEnd + 1].
   */
  static BV
  boundingVolume(const Box& a_box) noexcept;

  /**
   * @brief Build the spatial index over the boxes of every level.
   * @details One tree per level over that level's boxes, built once the box lists are final. The primitives are
   * the boxes' indices into the level's list and every bounding volume is the box itself, so a query returns the
   * boxes whose bounds meet it and the caller applies the exact test.
   */
  void
  buildBoxTrees();

  /**
   * @brief Build one spatial index over a list of boxes.
   * @param[in] a_boxes The boxes.
   * @return The tree, holding the boxes' indices into the list, or null if the list is empty.
   */
  std::shared_ptr<BoxTree>
  buildTree(const Vector<Box>& a_boxes) const;

  /**
   * @brief The boxes of a list that intersect a box, through the list's spatial index.
   * @param[in] a_tree  Index over the list, which may be null.
   * @param[in] a_boxes The list.
   * @param[in] a_box   Box to intersect with.
   * @return Indices into the list, each once and in increasing index order. Empty if the tree is null.
   */
  static Vector<int>
  meeting(const std::shared_ptr<BoxTree>& a_tree, const Vector<Box>& a_boxes, const Box& a_box);

  /**
   * @brief Tag the cells on the coarse side of a level boundary that the level above it would cross twice, or
   * pierce through the middle of a shared face.
   * @details A cell whose edge carries no crossing while each of its halves carries one describes a surface that
   * enters and leaves through that edge. Nothing is wrong with it until the level above describes the other side
   * of that face: the coarse chord then has no crossing to match the two the children have, and the two
   * descriptions cannot be reconciled. Such a cell is tagged so that the level above covers it too.
   *
   * Only the cells on the coarse side of a level boundary are examined -- a cell whose neighbours are all at its
   * own level takes its chords from the same nodes they do, and a cell the level above already covers is not on
   * the coarse side of anything. That is a shell around the tiled region rather than its volume, so the test is
   * cheap however deep the levels go.
   *
   * Face neighbours are the whole test, even though the four cells meeting along a doubly crossed edge can
   * include one that meets the refined region along that edge alone. Of the other three, the two sharing a face
   * with the refined one carry the same edge and are tagged on this pass, and once they are refined the fourth
   * has a refined face neighbour and is taken on the next, which is what the repeated passes are for.
   *
   * A face toward the level above that is pierced at its middle (piercedSeamFace) is tagged for the same reason:
   * the level above describes an opening there that the cell cannot match.
   * @param[in,out] a_tags Tags, in the tiler's levels; cells are added to them.
   * @return True if any cell was tagged, so that the tiles must be built again.
   */
  bool
  tagUnresolvedSeams(Vector<IntVectSet>& a_tags) const;

  /**
   * @brief Build the spatial index over the cut tiles of every level.
   * @details One tree per level over that level's tiles, as buildBoxTrees indexes its boxes. Built once the
   * tiles exist, which is before the boxes are decimated.
   */
  void
  buildTileTrees();

  /**
   * @brief Build the spatial index over the boxes of one level.
   * @param[in] a_level Level, 0 being the coarsest.
   */
  void
  buildBoxTree(const int a_level);

  /**
   * @brief Boxes of a level that intersect a box.
   * @param[in] a_level Level, 0 being the coarsest.
   * @param[in] a_box   Box on that level.
   * @return Indices into m_boxes[a_level] of the boxes that intersect it, each once and in increasing order.
   */
  Vector<int>
  boxesMeeting(const int a_level, const Box& a_box) const;

  /**
   * @brief Cut tiles of a level that intersect a box.
   * @param[in] a_level Level, at or above the start level.
   * @param[in] a_box   Box on that level.
   * @return Indices into m_cutTiles[a_level] of the tiles that intersect it, each once and in increasing order.
   */
  Vector<int>
  tilesMeeting(const int a_level, const Box& a_box) const;

  /**
   * @brief Index of the box of a level that contains a cell, which one box does on a level that is whole.
   * @param[in] a_level Level, at or below the start level.
   * @param[in] a_cell  Cell on that level.
   * @return Its box. A cell held by no box or by several stops the run, since the level is then not whole.
   */
  int
  containingBox(const int a_level, const IntVect& a_cell) const;

  /**
   * @brief Step 4: cut every hit box down to what the tiles left of it, and replace the lists on the tiled
   * levels with the result.
   * @details Pseudocode:
   *
   *   for lvl = m_startLevel + 1 .. m_stopLevel:
   *     new list = every tile on lvl with its two classifications
   *     for each box b on lvl:
   *       tiles = { t : a_tileHosts[lvl][t] == b }
   *       if tiles is empty:                         new list += b with its two classifications
   *       else if b is irregular in some phase:      nothing, the tiles cover it
   *       else:                                      new list += (b minus tiles) with b's two classifications
   *                            -- first implementation: TreeIntVectSet in tile coordinates, then createBoxes;
   *                            -- correct and octree-graded, not tight; the packer is replaceable here
   *     m_boxes, m_gasTypes, m_solidTypes on lvl = new list
   *
   * @param[in] a_gasTileTypes   Gas-phase classification of each tile, from classifyTiles.
   * @param[in] a_solidTileTypes Solid-phase classification of each tile, from classifyTiles.
   * @param[in] a_tileHosts      Host of each tile, from classifyTiles.
   */
  void
  decimateBoxes(const Vector<Vector<GeometryService::InOut>>& a_gasTileTypes,
                const Vector<Vector<GeometryService::InOut>>& a_solidTileTypes,
                const Vector<Vector<int>>&                    a_tileHosts);

  /**
   * @brief Step 5: build the levels coarser than the start level, and push irregularity down onto every whole
   * level.
   * @details The coarser levels are built as ScanShop builds them, whole and each box classified on its own.
   * On its own a box's classification agrees with the level above only because classifyBox is conservative for
   * a signed-distance function; the second half makes the agreement hold by construction instead. Pseudocode:
   *
   *   for lvl = m_startLevel - 1 down to 0:
   *     m_boxes[lvl] = domainSplit(m_domains[lvl], m_maxBlockSize)   -- no block factor: these levels are not
   *                                                                  -- tiled and the coarsest may be smaller
   *                                                                  -- than a tile
   *     classifyBoxes(m_boxes[lvl], lvl) in both phases
   *
   *   for lvl = m_stopLevel - 1 down to 0, per phase:
   *     for each box b on lvl + 1 irregular in that phase:
   *       the box on lvl containing coarsen(b, 2) is irregular in that phase
   *       -- exactly one box contains it: every box is a whole super-tile, a whole refinement of one, or a union
   *       -- of whole tiles, and coarsen(b, 2) is at most half a tile wide on the same lattice.
   *
   * Runs after decimation: the coarser levels depend on nothing above them, and the push-down needs the final
   * lists of every level above the one it marks.
   */
  void
  buildCoarserLevels();

  /**
   * @brief Set up the geometry generation tool for the gas phase.
   * @param[in,out] a_geoserver     Geometry service object which is later used for making build the EB information.
   * @param[in]    a_finestDomain  Finest domain which will be used
   * @param[in]    a_probLo        Lower-left corner of simulation domain.
   * @param[in]    a_finestDx      Finest resolution which will be used, in each direction.
   */
  void
  buildGasGeometry(GeometryService*&    a_geoserver,
                   const ProblemDomain& a_finestDomain,
                   const RealVect&      a_probLo,
                   const RealVect&      a_finestDx);

  /**
   * @brief Set up the geometry generation tool for the solid phase, i.e. the part inside the dielectrics.
   * @param[in,out] a_geoserver     Geometry service object which is later used for making build the EB information.
   * @param[in]    a_finestDomain  Finest domain which will be used
   * @param[in]    a_probLo        Lower-left corner of simulation domain.
   * @param[in]    a_finestDx      Finest resolution which will be used, in each direction.
   */
  void
  buildSolidGeometry(GeometryService*&    a_geoserver,
                     const ProblemDomain& a_finestDomain,
                     const RealVect&      a_probLo,
                     const RealVect&      a_finestDx);
};

#include <CD_NamespaceFooter.H>

#endif
