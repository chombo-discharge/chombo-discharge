/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Realm.H
 * @brief  Declaration of the Realm class.
 * @author Robert Marskar
 */

#ifndef CD_REALM_H
#define CD_REALM_H

// Std includes
#include <map>
#include <set>

// Our includes
#include <CD_PhaseRealm.H>
#include <CD_EBAMRParticleMesh.H>
#include <CD_MultiFluidIndexSpace.H>
#include <CD_MFLevelGrid.H>
#include <CD_LevelTiles.H>
#include <CD_ParticleGhostMask.H>
#include <CD_PetscGrid.H>
#include <CD_ScratchPool.H>
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Alias for cutting down on the typic of booleans defined over AMR grids.
 */
using AMRMask = Vector<RefCountedPtr<LevelData<BaseFab<bool>>>>;

/**
 * @brief Class for holding multifluid Realms, which are the Realms that we actually use.
 */
class Realm
{
public:
  /**
   * @brief Identifier for perimal realm
   */
  const static std::string Primal;

  /**
   * @brief Identifier for perimal realm
   */
  const static std::string primal;

  /**
   * @brief Default constructor. Must subsequently call define
   */
  Realm();

  /**
   * @brief Disallowed copy ctor
   * @param[in] a_other Other realm
   */
  Realm(const Realm& a_other) = delete;

  /**
   * @brief Disallowed move ctor
   * @param[in] a_other Other realm
   */
  Realm(const Realm&& a_other) = delete;

  /**
   * @brief Disallowed copy assignment operator
   * @param[in] a_other Other realm
   */
  Realm&
  operator=(const Realm& a_other) = delete;

  /**
   * @brief Disallowed move assignment operator
   * @param[in] a_other Other realm
   */
  Realm&
  operator=(const Realm&& a_other) = delete;

  /**
   * @brief Destructor
   */
  ~Realm();

  /**
   * @brief The options of the realms, which form the mesh.realm block of a case.
   * @return The options.
   */
  static const Options&
  options();

  /**
   * @brief Full define function
   * @param[in] a_grids            Grids on each level, i.e. boxes and processor distributions
   * @param[in] a_domains          Problem domains
   * @param[in] a_refRat           Refinement ratios
   * @param[in] a_dx               Grid resolutions
   * @param[in] a_probLo           Lower-left corner of physical domain
   * @param[in] a_finestLevel      Finest grid level
   * @param[in] a_minBlockSize   Grid blocking factor
   * @param[in] a_maxBlockSize   Largest box size. Multigrid levels that are re-partitioned are split into boxes no
   * larger than this.
   * @param[in] a_ebGhost          Number of ghost cells used for geometric information when making operators
   * @param[in] a_numGhost         Number of ghost cells in data holders
   * @param[in] a_lsfGhost         Number of ghost cells used when computing the level set on the mesh
   * @param[in] a_srdOrder         State redistribution: order of the reconstruction (0 or 2)
   * @param[in] a_srdTargetVolFrac State redistribution: target volume fraction
   * @param[in] a_mgInterpOrder    Multigrid ghost cell interpolation order
   * @param[in] a_mgInterpRadius   Multigrid ghost cell interpolation radius
   * @param[in] a_mgInterpWeight   Multigrid ghost cell interpolation weight (for least squares)
   * @param[in] a_mirrorBandRadius Mirror deposition: band half-width in cells. Must not exceed a_numGhost.
   * @param[in] a_mirrorCondTol    Mirror deposition: smallest permitted eigenvalue ratio in the curvature fit.
   * @param[in] a_mirrorCreaseTol  Mirror deposition: largest permitted fit residual before falling back to J = 1.
   * @param[in] a_centroidInterpType  Stencil type for interpolation from cell centers to cell centroids
   * @param[in] a_ebInterpType     Stencil type for interpolation from cell centers to eb centroids
   * @param[in] a_baseif           Implicit/signed distance function
   * @param[in] a_mfis             EBIndexSpace discrete information
   */
  void
  define(const Vector<DisjointBoxLayout>&                           a_grids,
         const Vector<ProblemDomain>&                               a_domains,
         const Vector<int>&                                         a_refRat,
         const Vector<RealVect>&                                    a_dx,
         const RealVect&                                            a_probLo,
         const int                                                  a_finestLevel,
         const int                                                  a_minBlockSize,
         const int                                                  a_maxBlockSize,
         const int                                                  a_ebGhost,
         const int                                                  a_numGhost,
         const int                                                  a_lsfGhost,
         const int                                                  a_srdOrder,
         const Real                                                 a_srdTargetVolFrac,
         const int                                                  a_mgInterpOrder,
         const int                                                  a_mgInterpRadius,
         const int                                                  a_mgInterpWeight,
         const int                                                  a_mirrorBandRadius,
         const Real                                                 a_mirrorCondTol,
         const Real                                                 a_mirrorCreaseTol,
         const CellCentroidInterpolation::Type                      a_centroidInterpType,
         const EBCentroidInterpolation::Type                        a_ebInterpType,
         const std::map<phase::which_phase, RefCountedPtr<BaseIF>>& a_baseif,
         const RefCountedPtr<MultiFluidIndexSpace>&                 a_mfis);

  /**
   * @brief Set grid method
   * @param[in] a_grids       New grids
   * @param[in] a_finestLevel New finest grid level
   * @details This sets m_grids to be a_grids, but does not perform a regrid of remaining members.
   */
  void
  setGrids(const Vector<DisjointBoxLayout>& a_grids, const int a_finestLevel);

  /**
   * @brief Perform pre-regrid operations
   */
  void
  preRegrid();

  /**
   * @brief Get the pool of temporaries on this realm.
   * @details The pool is emptied whenever the grids change (define, setGrids, preRegrid).
   * @return The scratch pool
   */
  ScratchPool&
  getScratchPool() noexcept;

  /**
   * @brief Regrid method for EBAMR base
   * @param[in] a_lmin Coarsest grid level that changed.
   * @details This regrids EBLevelGrid and iterators
   */
  void
  regridBase(const int a_lmin);

  /**
   * @brief Regrid method for EBAMR operators.
   * @param[in] a_lmin Coarsest grid level that changed.
   * @details This regrids all operators.
   */
  void
  regridOperators(const int a_lmin);

  /**
   * @brief Register an AMR operator
   * @param[in] a_operator Operator name
   * @param[in] a_phase Phase where operator is registered
   * @details Issues run-time error if a_operator can't be recognized
   */
  void
  registerOperator(const std::string& a_operator, const phase::which_phase a_phase);

  /**
   * @brief Register the multigrid levels.
   * @details The realm builds the multigrid levels of every phase, and their multifluid compositions, in each
   * regridOperators.
   * The levels coarser than AMR level 0 go down to the coarsest bottom domain registered, which is the one with the
   * smallest a_minCellsBottom. The bottom domain is the base AMR domain coarsened by 2 while its shortest side is at
   * least 2*a_minCellsBottom.
   * @param[in] a_minCellsBottom Smallest number of cells along any coordinate direction of the bottom domain.
   */
  void
  registerMultigrid(const int a_minCellsBottom);

  /**
   * @brief Get the multigrid levels for a phase.
   * @details See PhaseRealm::getMultigridLevelGrids().
   * @param[in] a_phase Phase
   * @return The multigrid levels under each AMR level.
   */
  const Vector<Vector<RefCountedPtr<EBLevelGrid>>>&
  getMultigridLevelGrids(const phase::which_phase a_phase) const;

  /**
   * @brief Get the coarse averaging between consecutive multigrid levels for a phase.
   * @details See PhaseRealm::getMultigridCoarseAverage().
   * @param[in] a_phase Phase
   * @return The coarse averaging of each multigrid level pair.
   */
  const Vector<Vector<RefCountedPtr<EBCoarAve>>>&
  getMultigridCoarseAverage(const phase::which_phase a_phase) const;

  /**
   * @brief Get the finer VoFs of the coarse VoFs of the coarsened fine grids, for a phase.
   * @details See PhaseRealm::getFinerVoFs().
   * @param[in] a_phase Phase
   * @return The finer-VoF lists of each AMR level pair.
   */
  const Vector<RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>>&
  getFinerVoFs(const phase::which_phase a_phase) const;

  /**
   * @brief Get the multigrid restriction between AMR levels for a phase.
   * @details See PhaseRealm::getMultigridRestriction().
   * @param[in] a_phase Phase
   * @return The restriction of each AMR level pair.
   */
  const Vector<RefCountedPtr<EBMGRestrict>>&
  getMultigridRestriction(const phase::which_phase a_phase) const;

  /**
   * @brief Get the multigrid prolongation between AMR levels for a phase.
   * @details See PhaseRealm::getMultigridProlongation().
   * @param[in] a_phase Phase
   * @return The prolongation of each AMR level pair.
   */
  const Vector<RefCountedPtr<EBMGProlong>>&
  getMultigridProlongation(const phase::which_phase a_phase) const;

  /**
   * @brief Get the restriction between consecutive multigrid levels for a phase.
   * @details See PhaseRealm::getMultigridLevelRestriction().
   * @param[in] a_phase Phase
   * @return The restriction of each multigrid level pair.
   */
  const Vector<Vector<RefCountedPtr<EBMGRestrict>>>&
  getMultigridLevelRestriction(const phase::which_phase a_phase) const;

  /**
   * @brief Get the prolongation between consecutive multigrid levels for a phase.
   * @details See PhaseRealm::getMultigridLevelProlongation().
   * @param[in] a_phase Phase
   * @return The prolongation of each multigrid level pair.
   */
  const Vector<Vector<RefCountedPtr<EBMGProlong>>>&
  getMultigridLevelProlongation(const phase::which_phase a_phase) const;

  /**
   * @brief Get the multifluid multigrid levels.
   * @details Composed from the phases' multigrid levels, with the same indexing as getMultigridLevelGrids().
   * @return The multifluid multigrid levels under each AMR level.
   */
  const Vector<Vector<RefCountedPtr<MFLevelGrid>>>&
  getMultigridMFLevelGrids() const;

  /**
   * @brief Query if an AMR operator has been registered
   * @param[in] a_operator operator name
   * @param[in] a_phase Phase where operator is registered
   * @return True if operator has been registered and false otherwise
   */
  bool
  queryOperator(const std::string& a_operator, const phase::which_phase a_phase) const;

  /**
   * @brief Register a mask
   * @param[in] a_mask Mask name
   * @param[in] a_buffer Buffer
   */
  void
  registerMask(const std::string& a_mask, const int a_buffer);

  /**
   * @brief Query if a mask has been registered
   * @param[in] a_mask Mask name
   * @return true if mask has been registered
   * @param[in] a_buffer Buffer
   */
  bool
  queryMask(const std::string& a_mask, const int a_buffer) const;

  /**
   * @brief Get refinement ratios
   * @return m_refinementRatios
   */
  const Vector<int>&
  getRefinementRatios() const;

  /**
   * @brief Get grid resolutions
   * @return m_dx
   */
  const Vector<RealVect>&
  getDx() const;

  /**
   * @brief Get AMR grids
   * @return m_grids
   */
  const Vector<DisjointBoxLayout>&
  getGrids() const;

  /**
   * @brief Get problem domains
   * @return Domains
   */
  const Vector<ProblemDomain>&
  getDomains() const;

  /**
   * @brief Get MFLevelGrids
   * @return M f level grid
   */
  Vector<RefCountedPtr<MFLevelGrid>>&
  getMFLevelGrid();

  /**
   * @brief Get the coarsened grids
   * @details The returned vector contains the coarsened grids. Entry on level lvl=0 contains the coarsening of level
   * lvl=1 and so on. The top level is undefined because there was no finer grid from which we can coarsen.
   * @return M f level grid co fi
   */
  Vector<RefCountedPtr<MFLevelGrid>>&
  getMFLevelGridCoFi();

  /**
   * @brief Get the refined grids
   * @details The returned vector contains the refined grids. Entry on level lvl=1 contains the refinement of level
   * lvl=0 and so on. The bottom level is undefined because there was no coarser grid from which we can refine.
   * @return M f level grid fi co
   */
  Vector<RefCountedPtr<MFLevelGrid>>&
  getMFLevelGridFiCo();

  /**
   * @brief Get EBIndexSpace for particular phase
   * @param[in] a_phase Phase
   * @return E b index space
   */
  const RefCountedPtr<EBIndexSpace>&
  getEBIndexSpace(const phase::which_phase a_phase) const;

  /**
   * @brief Get EBISLayout for particular phase
   * @param[in] a_phase Phase
   * @return E b i s layout
   */
  const Vector<EBISLayout>&
  getEBISLayout(const phase::which_phase a_phase) const;

  /**
   * @brief Get EBLevelGrid for particular phase
   * @param[in] a_phase Phase
   * @return E b level grid
   */
  const Vector<RefCountedPtr<EBLevelGrid>>&
  getEBLevelGrid(const phase::which_phase a_phase) const;

  /**
   * @brief Get coarsened fine EBLevelGrid for particular phase
   * @param[in] a_phase Phase
   * @return E b level grid co fi
   */
  const Vector<RefCountedPtr<EBLevelGrid>>&
  getEBLevelGridCoFi(const phase::which_phase a_phase) const;

  /**
   * @brief Get VoFIterators covering all cut-cells (singly- and multiply-cut) for a particular phase.
   * @details For a pass covering only multiply-cut cells, use getMultiCutVofIterator instead.
   * @param[in] a_phase Phase (gas or solid)
   * @return Per-level LayoutData of VoFIterators covering all irregular cells
   */
  Vector<RefCountedPtr<LayoutData<VoFIterator>>>&
  getVofIterator(const phase::which_phase a_phase) const;

  /**
   * @brief Get the faces of the cut cells in each grid patch and its first layer of ghost cells, for a phase.
   * @details Components 2*dir and 2*dir + 1 hold the faces on the low and high side in direction dir. The operator
   * s_cut_cell_faces must be registered for the phase.
   * @param[in] a_phase Phase (gas or solid)
   * @return Per-level LayoutData of the faces of the cut cells
   */
  const Vector<RefCountedPtr<LayoutData<BaseIVFAB<FaceStencil>>>>&
  getCutCellFaces(const phase::which_phase a_phase) const;

  /**
   * @brief Get VoFIterators restricted to multiply-cut cells for a particular phase
   * @param[in] a_phase Phase
   * @return Multi-cut vof iterator
   */
  Vector<RefCountedPtr<LayoutData<VoFIterator>>>&
  getMultiCutVofIterator(const phase::which_phase a_phase) const;

  /**
   * @brief Get face iterators with FaceStop::SurroundingWithBoundary over cut-cell faces in each valid grid box for a
   * particular phase.
   * @details Includes domain-boundary faces. For cell-to-face averaging that excludes domain boundary
   * faces, use getFaceIteratorNoBoundary. For faces that extend into the tangential ghost layer, use
   * getFaceIteratorWithTangentialGhosts.
   * @param[in] a_phase Phase (gas or solid)
   * @return Per-level LayoutData of FaceIterator arrays (one per coordinate direction)
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getFaceIterator(const phase::which_phase a_phase) const;

  /**
   * @brief Get face iterators with FaceStop::SurroundingNoBoundary over cut-cell faces in each valid grid box for a
   * particular phase.
   * @details Domain boundary faces are excluded. Intended for cell-to-face averaging where boundary
   * faces are fixed up separately. For iterators that include domain boundary faces, use getFaceIterator.
   * @param[in] a_phase Phase (gas or solid)
   * @return Per-level LayoutData of FaceIterator arrays (one per coordinate direction)
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getFaceIteratorNoBoundary(const phase::which_phase a_phase) const;

  /**
   * @brief Get per-direction face iterators covering cut-cell faces that reach into the tangential ghost layer.
   * @details For the iterator in direction dir, the underlying IVS covers irregular cells in a box grown by 1
   * in the two directions tangential to dir; the dir extent stays at the valid box. Domain boundary faces are
   * excluded (FaceStop::SurroundingNoBoundary). Callers require at least 1 ghost layer in cell data.
   * @param[in] a_phase Phase
   * @return Tangential-ghost face iterator
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getFaceIteratorWithTangentialGhosts(const phase::which_phase a_phase) const;

  /**
   * @brief Get face iterators restricted to multiply-cut faces in each valid grid box.
   * @details Only faces abutting multiply-cut cells (cells with more than one VoF) are visited.
   * Faces are enumerated with FaceStop::SurroundingNoBoundary.
   * @param[in] a_phase Phase
   * @return Multi-cut face iterator
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getMultiCutFaceIterator(const phase::which_phase a_phase) const;

  /**
   * @brief Get face iterators over the domain faces on one side of the domain, in each valid grid box.
   * @details The iterator in direction dir visits the domain faces of the cells next to the a_side domain side,
   * including faces of regular cells. Faces are enumerated with FaceStop::AllBoundaryOnly.
   * @param[in] a_phase Phase
   * @param[in] a_side  Domain side
   * @return Domain-face iterator
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getDomainFaceIterator(const phase::which_phase a_phase, const Side::LoHiSide a_side) const;

  /**
   * @brief Get face iterators over the domain faces on one side of the domain, in each grid box grown by one cell in
   * the tangential directions.
   * @param[in] a_phase Phase
   * @param[in] a_side  Domain side
   * @return Domain-face iterator that includes the first tangential ghost layer
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getDomainFaceIteratorWithTangentialGhosts(const phase::which_phase a_phase, const Side::LoHiSide a_side) const;

  /**
   * @brief Get objects for computing "non-conservative divergences"
   * @param[in] a_phase Phase
   * @return Non conservative divergence
   */
  const Vector<RefCountedPtr<EBNonConservativeDivergence>>&
  getNonConservativeDivergence(const phase::which_phase a_phase) const;

  /**
   * @brief Get objects for computing interpolation of cell-centered data to cell centroids.
   * @param[in] a_phase Phase
   * @return Cell centroid interpolation
   */
  const Vector<RefCountedPtr<CellCentroidInterpolation>>&
  getCellCentroidInterpolation(const phase::which_phase a_phase) const;

  /**
   * @brief Get objects for computing interpolation of cell-centered data to EB centroids
   * @param[in] a_phase Phase
   * @return E b centroid interpolation
   */
  const Vector<RefCountedPtr<EBCentroidInterpolation>>&
  getEBCentroidInterpolation(const phase::which_phase a_phase) const;

  /**
   * @brief Get data coarsening utility
   * @param[in] a_phase Phase
   * @return Coarse average
   */
  Vector<RefCountedPtr<EBCoarAve>>&
  getCoarseAverage(const phase::which_phase a_phase);

  /**
   * @brief Get the multigrid interpolator
   * @param[in] a_phase Phase
   * @return Multigrid interpolator
   */
  Vector<RefCountedPtr<EBMultigridInterpolator>>&
  getMultigridInterpolator(const phase::which_phase a_phase);

  /**
   * @brief Get the particle mesh operator
   * @param[in] a_phase Which phase
   * @return Particle mesh
   */
  EBAMRParticleMesh&
  getParticleMesh(const phase::which_phase a_phase);

  /**
   * @brief Get the particle mesh operator
   * @param[in] a_phase Which phase
   * @return Surface deposition
   */
  EBAMRSurfaceDeposition&
  getSurfaceDeposition(const phase::which_phase a_phase);

  /**
   * @brief Get gradient operator
   * @param[in] a_phase Phase
   * @return Gradient op
   */
  const Vector<RefCountedPtr<EBGradient>>&
  getGradientOp(const phase::which_phase a_phase) const;

  /**
   * @brief Get ghost cell interpolator
   * @param[in] a_phase Phase
   * @return Ghost cell interpolator
   */
  Vector<RefCountedPtr<EBGhostCellInterpolator>>&
  getGhostCellInterpolator(const phase::which_phase a_phase);

  /**
   * @brief Get piecewise linear ghost cell interpolation utility
   * @param[in] a_phase Phase
   * @return Fine interp
   */
  Vector<RefCountedPtr<EBCoarseToFineInterp>>&
  getFineInterp(const phase::which_phase a_phase);

  /**
   * @brief Get flux register utility
   * @param[in] a_phase Phase
   * @return Flux register
   */
  Vector<RefCountedPtr<EBReflux>>&
  getFluxRegister(const phase::which_phase a_phase);

  /**
   * @brief Get the redistribution operators
   * @param[in] a_phase Phase (gas or solid)
   * @return Redistribution op
   */
  Vector<RefCountedPtr<EBMassRedistribution>>&
  getMassRedistributionOp(const phase::which_phase a_phase);

  /**
   * @brief Get the state redistribution
   * @param[in] a_phase Phase (gas or solid)
   * @return State redistribution on all levels
   */
  const RefCountedPtr<EBStateRedistribution>&
  getStateRedistribution(const phase::which_phase a_phase);

  /**
   * @brief Get level-set function
   * @param[in] a_phase Phase
   * @return Levelset
   */
  const EBAMRFAB&
  getLevelset(const phase::which_phase a_phase) const;

  /**
   * @brief Get the regular-cell mask (value 1 in regular cells, 0 elsewhere) for a phase.
   * @param[in] a_phase Phase
   * @return Regular-cell mask
   */
  const EBAMRCellData&
  getRegularCells(const phase::which_phase a_phase) const;

  /**
   * @brief Get the covered-cell mask (value 1 in covered cells, 0 elsewhere) for a phase.
   * @param[in] a_phase Phase
   * @return Covered-cell mask
   */
  const EBAMRCellData&
  getCoveredCells(const phase::which_phase a_phase) const;

  /**
   * @brief Get the non-covered-cell mask (1 in regular/irregular cells, 0 in covered cells) for a phase.
   * @param[in] a_phase Phase
   * @return Non-covered-cell mask
   */
  const EBAMRCellData&
  getNotCoveredCells(const phase::which_phase a_phase) const;

  /**
   * @brief Get the irregular-cell mask (value 1 in irregular cells, 0 elsewhere) for a phase.
   * @param[in] a_phase Phase
   * @return Irregular-cell mask
   */
  const EBAMRCellData&
  getIrregularCells(const phase::which_phase a_phase) const;

  /**
   * @brief Get the per-band-cell surface data used by mirrored deposition, for a phase.
   * @param[in] a_phase Phase (gas or solid)
   * @return Mirror surface data
   */
  const EBAMRCellData&
  getMirrorSurfaceData(const phase::which_phase a_phase) const;

  /**
   * @brief Get, per level, whether that level has any cut cell anywhere in the domain, for a phase.
   * @param[in] a_phase Phase (gas or solid)
   * @return Per-level cut-cell presence, all-reduced
   */
  const Vector<int>&
  getMirrorHasCutCells(const phase::which_phase a_phase) const;

  /**
   * @brief Get AMR mask
   * @return Mask
   * @param[in] a_mask Mask
   * @param[in] a_buffer Buffer
   */
  const AMRMask&
  getMask(const std::string& a_mask, const int a_buffer) const;

  /**
   * @brief Get all valid cells
   * @return Valid cells
   */
  const AMRMask&
  getValidCells() const;

  /**
   * @brief Register a particle ghost-mask width so it is (re)built at every regrid.
   * @details Downstream code must register a width before it can fetch the corresponding masks. Widths
   * are deduplicated, so several consumers may safely request the same width. No masks are built at all
   * unless at least one width has been registered.
   * @param[in] a_width Ghost width (cells). Must be > 0; a run-time error is thrown otherwise.
   */
  void
  registerParticleGhostMask(const int a_width) noexcept;

  /**
   * @brief Register a particle ghost-mask width and build its masks now if they do not exist yet.
   * @details For consumers whose widths depend on settings that can change at run time. Later regrids rebuild the
   * masks like those of any registered width. Before the first regrid this only registers the width.
   * @param[in] a_width Ghost width (cells). Must be > 0 and < min_block_size.
   */
  void
  defineParticleGhostMask(const int a_width) noexcept;

  /**
   * @brief Get the same-level particle ghost mask for a registered width.
   * @param[in] a_width Registered ghost width.
   * @return The per-level same-level mask for a_width. Aborts if the width was not registered.
   */
  const AMRParticleGhostMask&
  getParticleGhostMask(const int a_width) const noexcept;

  /**
   * @brief Get the fine-to-coarse particle ghost mask for a registered width.
   * @param[in] a_width Registered ghost width.
   * @return The per-level fine-to-coarse mask for a_width. Aborts if the width was not registered.
   */
  const AMRParticleGhostMask&
  getParticleGhostMaskFineToCoar(const int a_width) const noexcept;

  /**
   * @brief Get the coarse-to-fine particle ghost mask for a registered width.
   * @param[in] a_width Registered ghost width.
   * @return The per-level coarse-to-fine mask for a_width. Aborts if the width was not registered.
   */
  const AMRParticleGhostMask&
  getParticleGhostMaskCoarToFine(const int a_width) const noexcept;

  /**
   * @brief Get a trivial (empty) particle ghost mask that scatters no particles.
   * @details Pass this to ParticleContainer::fillGhost for a direction that should not scatter. It holds
   * no levels, so a fill over it is a no-op.
   * @return A static empty mask.
   */
  const AMRParticleGhostMask&
  getTrivialParticleGhostMask() const noexcept;

  /**
   * @brief Get the boundary-exposure mask for a registered particle ghost width.
   * @details See m_particleGhostExposure' own docs for what "exposed" means and why the mask carries no
   * ghost cells.
   * @param[in] a_width Registered ghost width.
   * @return The per-level exposure mask for a_width. Aborts if the width was not registered.
   */
  const AMRMask&
  getParticleGhostExposure(const int a_width) const noexcept;

  /**
   * @brief Get the tiled space
   * @return Level tiles
   */
  const Vector<RefCountedPtr<LevelTiles>>&
  getLevelTiles() const noexcept;

  /**
   * @brief Find the (finest) grid box covering a physical position.
   * @details O(1) point->block query delegating to the shared LevelTiles::findDestination core over this
   * Realm's LevelTiles: the position is mapped to a min_block_size tile by integer division, then looked up in
   * the per-level tile->box hash, finest level first. Works for variable-sized/anisotropic boxes because every
   * box is registered under all the min tiles it covers. This is the same mapping ParticleContainer uses to bin
   * particles, exposed for any user that needs to know which box owns a point.
   * @param[in] a_pos Physical position.
   * @return {level, gridIndex, rank, valid}. valid is false (and the other fields are unspecified) when no box
   * covers the point.
   */
  LevelTiles::LevelAndBox
  getLevelAndBox(const RealVect& a_pos) const noexcept;

#ifdef CH_USE_PETSC
  /**
   * @brief Get the PETSc grid object
   * @return The PETSc grid for this realm.
   */
  const RefCountedPtr<PetscGrid>&
  getPetscGrid() const noexcept;
#endif

protected:
  /**
   * @brief Realm defined or not
   */
  bool m_isDefined;

  /**
   * @brief Realm verbosity. Used for debugging.
   */
  int m_verbosity;

  /**
   * @brief Finest AMR level
   */
  int m_finestLevel;

  /**
   * @brief Blocking factor
   */
  int m_minBlockSize;

  /**
   * @brief Largest box size
   */
  int m_maxBlockSize;

  /**
   * @brief Smallest number of cells along any direction of the bottom domain, over all registered multigrid users.
   * @details Negative when nothing registered, in which case the realm builds no multigrid levels.
   */
  int m_mgMinCellsBottom;

  /**
   * @brief Number of ghost cells
   */
  int m_numGhost;

  /**
   * @brief Physical coordinates of lower-left corner in simulation domain
   */
  RealVect m_probLo;

  /**
   * @brief Grid resolutions
   */
  Vector<RealVect> m_dx;

  /**
   * @brief Refinement ratios
   */
  Vector<int> m_refinementRatios;

  /**
   * @brief AMR grids
   */
  Vector<DisjointBoxLayout> m_grids;

  /**
   * @brief Domains
   */
  Vector<ProblemDomain> m_domains;

  /**
   * @brief MFLevelGrids
   */
  Vector<RefCountedPtr<MFLevelGrid>> m_mflg;

  /**
   * @brief Coarsened grids. Entry lvl contains the coarsened version of grids on level lvl+1
   */
  Vector<RefCountedPtr<MFLevelGrid>> m_mflgCoFi;

  /**
   * @brief Refined grids. Entry lvl+1 contains the refined version of grids on level lvl
   */
  Vector<RefCountedPtr<MFLevelGrid>> m_mflgFiCo;

  /**
   * @brief Multifluid multigrid levels, with the same indexing as PhaseRealm::m_mgLevelGrids.
   */
  Vector<Vector<RefCountedPtr<MFLevelGrid>>> m_mgMflg;

  /**
   * @brief Level "tiles" -- i.e. the grids viewed as constant-size boxes.
   */
  Vector<RefCountedPtr<LevelTiles>> m_levelTiles;

  /**
   * @brief Index spaces
   */
  RefCountedPtr<MultiFluidIndexSpace> m_multifluidIndexSpace;

  /**
   * @brief Mask which is true for all valid cells
   */
  AMRMask m_validCells;

  /**
   * @brief Registered particle ghost-mask widths (>0). Persist across regrids; the masks below are
   * (re)built for exactly these widths in defineParticleGhostMasks().
   */
  std::set<int> m_particleGhostMaskWidths;

  /**
   * @brief Same-level particle ghost masks, keyed by ghost width. Per width: indexed by source level, and
   * per source box maps a source cell to the same-level boxes whose ghosted region covers it.
   */
  std::map<int, AMRParticleGhostMask> m_particleGhostMask;

  /**
   * @brief Fine-to-coarse particle ghost masks, keyed by ghost width. Per width: indexed by source level
   * (>=1); per source (fine) box maps a source cell to the coarser-level boxes whose ghosted region covers it.
   */
  std::map<int, AMRParticleGhostMask> m_particleGhostMaskFineToCoar;

  /**
   * @brief Coarse-to-fine particle ghost masks, keyed by ghost width. Per width: indexed by source level
   * (<finest); per source (coarse) box maps a source cell to the finer-level boxes whose ghosted region covers it.
   */
  std::map<int, AMRParticleGhostMask> m_particleGhostMaskCoarToFine;

  /**
   * @brief Particle boundary-exposure masks, keyed by ghost width. Per width: indexed by level, true in
   * every cell that has at least one outgoing ghost-shipment target in ANY direction -- i.e. the OR over
   * the same-level, fine-to-coarse and coarse-to-fine masks of numTargets(cell) > 0.
   * @details A cell is "exposed" when a particle sitting in it is visible to some other box, so a consumer
   * that wants to act on such a particle unilaterally cannot: some other box may be acting on the same
   * particle in the same round. The mergers ask this question per particle, every timestep, for data that
   * changes only when the masks it is derived from do -- hence caching it here, beside those masks and
   * rebuilt by the same function.
   *
   * Carries NO ghost cells, deliberately: only cells holding a RESIDENT particle are ever queried, and
   * resident means the cell lies in the patch's own box. A ghost particle's cell lies outside the box and
   * would in any case violate ParticleGhostMask::numTargets()' own precondition.
   */
  std::map<int, AMRMask> m_particleGhostExposure;

#ifdef CH_USE_PETSC
  /**
   * @brief PETSc grid
   */
  RefCountedPtr<PetscGrid> m_petscGrid;
#endif

  /**
   * @brief Phase realms.
   * @details Mutable because some of the operators are mutable.
   */
  mutable std::map<phase::which_phase, RefCountedPtr<PhaseRealm>> m_realms;

  /**
   * @brief Implicit/signed distance functions on each phase
   */
  std::map<phase::which_phase, RefCountedPtr<BaseIF>> m_baseif;

  /**
   * @brief Masks
   */
  std::map<std::pair<std::string, int>, AMRMask> m_masks;

  /**
   * @brief Pool of temporaries on this realm, built on the current grids.
   */
  ScratchPool m_scratchPool;

  /**
   * @brief Define MFLevelGrid
   * @param[in] a_lmin Coarsest level that changed during regrid
   */
  void
  defineMFLevelGrid(const int a_lmin);

  /**
   * @brief Define the multigrid levels of every phase, and their multifluid compositions.
   * @details Under AMR level 0 this adds factor 2 coarsenings down to the coarsest registered bottom domain, and
   * re-partitions every level that covers the whole domain into boxes as large as m_maxBlockSize allows. Under a finer
   * AMR level with a refinement ratio larger than 2 this adds one intermediate level, which is a direct coarsening of
   * the AMR level. Coarsening stops before a domain that is coarser than the bottom domain, or equal to an AMR level's
   * domain, or when the grids can not be coarsened. Does nothing but clear the levels if no multigrid user registered.
   */
  void
  defineMultigridLevels();

  /**
   * @brief Get a factor 2 coarsening of a multigrid level.
   * @details A coarsening exists only if the fine domain and the fine grids are coarsenable by 2. When a_repartition
   * is true and the fine grids cover the whole domain, the coarse domain is split into boxes no larger than
   * m_maxBlockSize (rounded down to an even number), and the boxes are Morton ordered and load balanced. Otherwise the
   * fine boxes are coarsened directly, keeping their ranks.
   * @param[out] a_dblCoar     Coarse grids
   * @param[out] a_domainCoar  Coarse domain
   * @param[in]  a_dblFine     Fine grids
   * @param[in]  a_domainFine  Fine domain
   * @param[in]  a_repartition If true, re-partition the coarse domain when the fine grids cover the whole domain
   * @return True if a coarsening exists, and false otherwise.
   */
  bool
  getCoarserMultigridLayout(DisjointBoxLayout&       a_dblCoar,
                            ProblemDomain&           a_domainCoar,
                            const DisjointBoxLayout& a_dblFine,
                            const ProblemDomain&     a_domainFine,
                            const bool               a_repartition) const;

  /**
   * @brief Define masks
   * @param[in] a_lmin Coarsest level that changed during regrid
   */
  void
  defineMasks(const int a_lmin);

  /**
   * @brief Define outer particle halo mask.
   * @details This is a mask which is true on the OUTSIDE of a refinement boundary.
   * @param[in] a_lmin Coarsest level that changed during regrid
   */
  void
  defineOuterHaloMask(const int a_lmin);

  /**
   * @brief Define the outer particle halo masks. This is the level-version.
   * @param[out] a_coarMask   Mask
   * @param[in]  a_domainCoar Coarse domain
   * @param[in]  a_domainFine Fine domain
   * @param[in]  a_gridsCoar  Coarse grids
   * @param[in]  a_gridsFine  Fine grids
   * @param[in]  a_buffer     Buffer (i.e. width of "halo")
   * @param[in]  a_refRat     Refinement ratio between the two levels
   */
  void
  defineOuterHaloMask(LevelData<BaseFab<bool>>& a_coarMask,
                      const ProblemDomain&      a_domainCoar,
                      const ProblemDomain&      a_domainFine,
                      const DisjointBoxLayout&  a_gridsCoar,
                      const DisjointBoxLayout&  a_gridsFine,
                      const int                 a_buffer,
                      const int                 a_refRat);

  /**
   * @brief Define inner particle halo mask.
   * @details This is a mask which is true on the INSIDE of a refinement boundary. The buffer size is always
   * the number of COARSE grid cells. I.e., if one uses a refinement factor of 2, the first two strips of fine-grid
   * cells are set to true and the others to false.
   * @param[in] a_lmin Coarsest level that changed during regrid
   */
  void
  defineInnerHaloMask(const int a_lmin);

  /**
   * @brief Define a mask which is true on the outside (i.e., coarse side) of the refinement boundary
   * @param[in] a_lmin Description
   */
  void
  defineOuterCFMask(const int a_lmin);

  /**
   * @brief Define the outer cf region mask. This is the level-version.
   * @param[out] a_coarMask   Mask
   * @param[in]  a_domainCoar Coarse domain
   * @param[in]  a_domainFine Fine domain
   * @param[in]  a_gridsCoar  Coarse grids
   * @param[in]  a_gridsFine  Fine grids
   * @param[in]  a_buffer     Buffer
   * @param[in]  a_refRat     Refinement ratio between the two levels
   */
  void
  defineOuterCFMask(LevelData<BaseFab<bool>>& a_coarMask,
                    const ProblemDomain&      a_domainCoar,
                    const ProblemDomain&      a_domainFine,
                    const DisjointBoxLayout&  a_gridsCoar,
                    const DisjointBoxLayout&  a_gridsFine,
                    const int                 a_buffer,
                    const int                 a_refRat);

  /**
   * @brief Define a mask which is true on the inside (i.e., fine side) of the refinement boundary
   * @param[in] a_lmin Description
   */
  void
  defineInnerCFMask(const int a_lmin);

  /**
   * @brief Define the coarse-fine interface.
   * @details This is a mask which is true on the immediate outside of a refinement boundary.
   * @param[in] a_lmin Description
   */
  void
  defineCFIVS(const int a_lmin);

  /**
   * @brief Define the masks of the cells that are covered by the finer level.
   * @details For each registered s_covered_by_finer mask, with the buffer as the number of ghost cells. The mask is
   * true in the cells of the grids that are covered by the grids of the finer level, also in the ghost cells that
   * overlap other grid boxes of the level, and false elsewhere. All levels are rebuilt, whatever a_lmin is.
   * @param[in] a_lmin Coarsest grid level that changed.
   */
  void
  defineCoveredByFinerMask(const int a_lmin);

  /**
   * @brief Define the masks of the ghost cells that lie outside the grids of a level.
   * @details For each registered s_coarse_fine_ghost mask, with the buffer as the number of ghost cells. On levels
   * above the coarsest, the mask is true in the ghost cells that are inside the domain but outside the grids of the
   * level, which overlay valid cells of the coarser level. It is false elsewhere, and everywhere on the coarsest level.
   * All levels are rebuilt, whatever a_lmin is.
   * @param[in] a_lmin Coarsest grid level that changed.
   */
  void
  defineCoarseFineGhostMask(const int a_lmin);

  /**
   * @brief Define the valid cell region mask.
   */
  void
  defineValidCells();

  /**
   * @brief Define the tiled space
   */
  void
  defineLevelTiles() noexcept;

  /**
   * @brief Define the same-level, fine-to-coarse, and coarse-to-fine particle ghost masks on every level.
   * @details Allocates and fills the three per-level masks (m_particleGhostMask,
   * m_particleGhostMaskFineToCoar, m_particleGhostMaskCoarToFine) by delegating to
   * defineParticleGhostMaskSameLevel and defineParticleGhostMaskCrossLevel. Each mask records, per source
   * cell, the target boxes (grid index + receiving rank) that a particle in that cell must be scattered
   * to in that direction. Called from regridBase after the valid-cell and level-tile structures exist.
   * The ghost width is m_numGhost. Periodic boundaries are not handled.
   */
  void
  defineParticleGhostMasks() noexcept;

  /**
   * @brief Build the same-level, fine-to-coarse and coarse-to-fine particle ghost masks, and the exposure mask, for
   * one width.
   * @param[in] a_ghost Ghost width (cells). Must be < min_block_size.
   */
  void
  defineParticleGhostMasks(const int a_ghost) noexcept;

  /**
   * @brief Define the SAME-level particle ghost mask on one level.
   * @details For each box, records (per cell) the abutting same-level boxes whose grown region (the box
   * grown by a_ghost cells) covers the cell, together with the owning/receiving rank. Uses a
   * NeighborIterator to enumerate the abutting boxes, so the build is fully box-local -- no coarsen/refine
   * and no Copier -- and each box fills its own CSR in two passes (count, then packed fill).
   * NeighborIterator returns grow-by-one (abutting) neighbours only; this loses nothing because every box
   * is min_block_size-aligned and AmrMesh::sanityCheck enforces a_ghost < min_block_size, so two
   * non-abutting same-level boxes are always at least min_block_size (> a_ghost) apart and can never reach
   * into each other's ghost region. Periodic boundaries are not handled.
   * @param[out] a_mask   Per-box CSR ghost mask over a_dbl to fill.
   * @param[in]  a_dbl    This level's grids (both the source cells and the neighbour targets).
   * @param[in]  a_domain Problem domain at this level's resolution.
   * @param[in]  a_ghost  Ghost width (cells) defining each neighbour's grown region.
   */
  void
  defineParticleGhostMaskSameLevel(LayoutData<ParticleGhostMask>& a_mask,
                                   const DisjointBoxLayout&       a_dbl,
                                   const ProblemDomain&           a_domain,
                                   const int                      a_ghost) noexcept;

  /**
   * @brief Define the FINE-to-COARSE particle ghost mask on one level (targets on the next-coarser level).
   * @details Per source (fine) cell the mask holds every coarse box whose ghosted region (grown by a_ghost
   * COARSE cells) contains the cell's coarse footprint -- found by walking a ghostDefine Copier motion plan
   * (only overlapping box pairs are visited), and multi-valued since a cell may scatter to several coarse
   * boxes (e.g. diagonal coarse-fine cells). Sources are restricted to the INNER coarse-fine halo so the
   * nested interior is not scattered: the halo is built geometrically from the coarsened-fine footprint
   * (the ring outside each footprint box, minus the abutting footprint boxes = internal seams, grown back
   * inward), independent of the coarse grid's box decomposition. The ghost width is measured in coarse
   * (destination) cells and is a MINIMUM: each halo coarse cell refines to all its fine source children
   * (over-communication across the interface is accepted). Periodic boundaries are not handled.
   * @param[out] a_mask       Per-box CSR ghost mask over a_thisLayout (the fine level) to fill.
   * @param[in]  a_thisLayout This (fine, source) level's grids.
   * @param[in]  a_coarLayout The next-coarser (target) level's grids.
   * @param[in]  a_coarDomain Problem domain at the coarse (target) resolution.
   * @param[in]  a_refRat     Refinement ratio between the coarse level and this level.
   * @param[in]  a_ghost      Ghost width in coarse (destination) cells.
   */
  void
  defineParticleGhostMaskFineToCoar(LayoutData<ParticleGhostMask>& a_mask,
                                    const DisjointBoxLayout&       a_thisLayout,
                                    const DisjointBoxLayout&       a_coarLayout,
                                    const ProblemDomain&           a_coarDomain,
                                    const int                      a_refRat,
                                    const int                      a_ghost) noexcept;

  /**
   * @brief Define the COARSE-to-FINE particle ghost mask on one level (targets on the next-finer level).
   * @details Per source (coarse) cell the mask holds every fine box whose ghosted region (grown by a_ghost
   * FINE cells) contains any of the cell's fine children -- found by walking a ghostDefine Copier motion
   * plan (only overlapping box pairs are visited), and multi-valued since a cell may scatter to several
   * fine boxes. The fine reach is coarsened to whole coarse source cells, and only VALID coarse cells
   * (those not covered by the finer level) are kept -- that is the coarse-side outer halo. The ghost width
   * is measured in fine (destination) cells and is a MINIMUM: whole coarse source cells overlapping the
   * halo are recorded (over-communication across the interface is accepted). Periodic boundaries are not
   * handled.
   * @param[out] a_mask       Per-box CSR ghost mask over a_thisLayout (the coarse level) to fill.
   * @param[in]  a_thisLayout This (coarse, source) level's grids.
   * @param[in]  a_fineLayout The next-finer (target) level's grids.
   * @param[in]  a_validCells This (coarse) level's valid-cell mask; source cells are kept only where valid.
   * @param[in]  a_fineDomain Problem domain at the fine (target) resolution.
   * @param[in]  a_refRat     Refinement ratio between this level and the fine level.
   * @param[in]  a_ghost      Ghost width in fine (destination) cells.
   */
  void
  defineParticleGhostMaskCoarToFine(LayoutData<ParticleGhostMask>&  a_mask,
                                    const DisjointBoxLayout&        a_thisLayout,
                                    const DisjointBoxLayout&        a_fineLayout,
                                    const LevelData<BaseFab<bool>>& a_validCells,
                                    const ProblemDomain&            a_fineDomain,
                                    const int                       a_refRat,
                                    const int                       a_ghost) noexcept;

  /**
   * @brief Define the boundary-exposure mask on one level from that level's three particle ghost masks.
   * @details Sets a cell true iff it has at least one outgoing ghost-shipment target in any direction; see
   * m_particleGhostExposure' own docs for what the mask is for. a_hasCoar/a_hasFine say whether the
   * fine-to-coarse/coarse-to-fine masks are actually defined on this level -- they are allocated but left
   * undefined on level 0 and on the finest level respectively, and must not be queried there.
   * @param[out] a_exposure   Per-box boolean mask over a_dbl to fill (no ghost cells).
   * @param[in]  a_dbl        This level's grids.
   * @param[in]  a_same       This level's same-level ghost mask.
   * @param[in]  a_fineToCoar This level's fine-to-coarse ghost mask. Only read if a_hasCoar.
   * @param[in]  a_coarToFine This level's coarse-to-fine ghost mask. Only read if a_hasFine.
   * @param[in]  a_hasCoar    Whether a coarser level exists (i.e. a_fineToCoar is defined).
   * @param[in]  a_hasFine    Whether a finer level exists (i.e. a_coarToFine is defined).
   */
  void
  defineParticleGhostExposure(LevelData<BaseFab<bool>>&            a_exposure,
                              const DisjointBoxLayout&             a_dbl,
                              const LayoutData<ParticleGhostMask>& a_same,
                              const LayoutData<ParticleGhostMask>& a_fineToCoar,
                              const LayoutData<ParticleGhostMask>& a_coarToFine,
                              const bool                           a_hasCoar,
                              const bool                           a_hasFine) noexcept;

  /**
   * @brief Define the PETSc composite grid
   */
  void
  definePetscGrid() noexcept;

  /**
   * @brief Get a particular realm
   * @param[in] a_phase Phase
   * @return Realm
   */
  PhaseRealm&
  getRealm(const phase::which_phase a_phase);
};

#include <CD_NamespaceFooter.H>

#endif
