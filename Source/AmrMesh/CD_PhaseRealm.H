/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_PhaseRealm.H
 * @brief  Declaration of the PhaseRealm class.
 * @author Robert Marskar
 */

#ifndef CD_PHASEREALM_H
#define CD_PHASEREALM_H

// Std includes
#include <array>

// Chombo includes
#include <DisjointBoxLayout.H>
#include <ProblemDomain.H>
#include <BaseIVFAB.H>
#include <Stencils.H>

// Our includes
#include <CD_ComputationalGeometry.H>
#include <CD_MultiFluidIndexSpace.H>
#include <CD_LoadBalancing.H>
#include <CD_MFLevelGrid.H>
#include <CD_EBCoarAve.H>
#include <CD_EBMGRestrict.H>
#include <CD_EBMGProlong.H>
#include <CD_EBReflux.H>
#include <CD_DomainFluxIFFAB.H>
#include <CD_DomainFluxIFFABFactory.H>
#include <CD_EBMultigridInterpolator.H>
#include <CD_EBGradient.H>
#include <CD_EBMassRedistribution.H>
#include <CD_EBAMRParticleMesh.H>
#include <CD_EBAMRSurfaceDeposition.H>
#include <CD_EBCoarseToFineInterp.H>
#include <CD_EBGhostCellInterpolator.H>
#include <CD_EBNonConservativeDivergence.H>
#include <CD_CellCentroidInterpolation.H>
#include <CD_EBCentroidInterpolation.H>
#include <CD_EBStateRedistribution.H>
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

// These are operators that can be defined.
static const std::string s_outer_cf_region     = "outer_cf_region";     // Outside coarse-fine region
static const std::string s_inner_cf_region     = "inner_cf_region";     // Inside coarse-fine region
static const std::string s_outer_particle_halo = "outer_particle_halo"; // Outside particle halo region
static const std::string s_inner_particle_halo = "inner_particle_halo"; // Inside particle halo region
static const std::string s_cfivs               = "cfivs";               // Coarse-fine interface
static const std::string s_eb_gradient         = "eb_gradient";         // For computing gradients
static const std::string s_eb_irreg_interp     = "eb_irreg_interp";     // For data recentering
static const std::string s_eb_coar_ave         = "eb_coar_ave";         // For coarsening
static const std::string s_eb_fill_patch       = "eb_fill_patch";       // For regridding data
static const std::string s_eb_fine_interp      = "eb_fine_interp";      // For linearly filling ghost cells
static const std::string s_eb_flux_reg         = "eb_flux_reg";         // For flux registration
static const std::string s_eb_mass_redist      = "eb_mass_redist";      // For mass redistribution
static const std::string s_eb_state_redist     = "eb_state_redist";     // For state redistribution
static const std::string s_covered_by_finer    = "covered_by_finer";    // Cells covered by the finer level
static const std::string s_coarse_fine_ghost   = "coarse_fine_ghost";   // Cells outside the grids, inside the domain
static const std::string s_noncons_div         = "eb_non_cons_div";     // For computing non-conservative divergences
static const std::string s_eb_multigrid        = "eb_multigrid";        // For multigrid interpolation
static const std::string s_levelset            = "levelset";            // For putting level-set on mesh
static const std::string s_particle_mesh       = "particle_mesh";       // For doing particle-mesh operations.
static const std::string s_mirror_deposition   = "mirror_deposition";   // For mirrored cut-cell deposition.
static const std::string s_cut_cell_faces      = "cut_cell_faces";      // For the faces of every cut cell.

/**
 * @brief Class that holds important things for doing AMR over a specific phase and processor distribution.
 * @details This class is essentially an EBAMR core-grid class, containing the usually EBAMR stuff within
 * a single EBIndexSpace. In thus contains a set of grids (DisjointBoxLayout) and the usual EB stuff
 * (EBLevelGrid, EBISLayout). In addition, it contains a bunch of operators that can be registered by the
 * user (through the user interface AmrMesh). These operators live in this class, and they can be fetched
 * e.g. by AmrMesh.
 * @note This class is a book-keeping class used by AmrMesh -- it is not meant for direct interaction.
 * @note To use run-time profiling/debugging, use PhaseRealm.profile=true or PhaseRealm.verbose=true
 */
class PhaseRealm
{
public:
  /**
   * @brief Default constructor. Must subsequently call define
   */
  PhaseRealm();

  /**
   * @brief Disallowed copy ctor
   * @param[in] a_other Other realm
   */
  PhaseRealm(const PhaseRealm& a_other) = delete;

  /**
   * @brief Disallowed move ctor
   * @param[in] a_other Other realm
   */
  PhaseRealm(const PhaseRealm&& a_other) = delete;

  /**
   * @brief Disallowed copy assignment operator
   * @param[in] a_other Other realm
   */
  PhaseRealm&
  operator=(const PhaseRealm& a_other) = delete;

  /**
   * @brief Disallowed move assignment operator
   * @param[in] a_other Other realm
   */
  PhaseRealm&
  operator=(const PhaseRealm&& a_other) = delete;

  /**
   * @brief Destructor
   */
  virtual ~PhaseRealm();

  /**
   * @brief The options of the realms, which form the mesh.phase_realm block of a case.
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
   * @param[in] a_centroidStencil  Stencil type for interpolation from cell centers to cell centroids
   * @param[in] a_ebStencil        Stencil type for interpolation from cell centers to eb centroids
   * @param[in] a_baseif           Implicit/signed distance function
   * @param[in] a_ebis             EBIndexSpace discrete information
   */
  void
  define(const Vector<DisjointBoxLayout>&      a_grids,
         const Vector<ProblemDomain>&          a_domains,
         const Vector<int>&                    a_refRat,
         const Vector<RealVect>&               a_dx,
         const RealVect&                       a_probLo,
         const int                             a_finestLevel,
         const int                             a_ebGhost,
         const int                             a_numGhost,
         const int                             a_lsfGhost,
         const int                             a_srdOrder,
         const Real                            a_srdTargetVolFrac,
         const int                             a_mgInterpOrder,
         const int                             a_mgInterpRadius,
         const int                             a_mgInterpWeight,
         const int                             a_mirrorBandRadius,
         const Real                            a_mirrorCondTol,
         const Real                            a_mirrorCreaseTol,
         const CellCentroidInterpolation::Type a_centroidStencil,
         const EBCentroidInterpolation::Type   a_ebStencil,
         const RefCountedPtr<BaseIF>&          a_baseif,
         const RefCountedPtr<EBIndexSpace>&    a_ebis);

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
   * @brief Define the multigrid levels on the given grids.
   * @details Entry 0 of each AMR level is that AMR level's EBLevelGrid, and entries k > 0 are defined on
   * a_mgGrids[lvl][k] with the ghost width of the data holders. The coarsened grids between each pair of
   * consecutive multigrid levels are defined as well. The finer-VoF lists, coarse averaging, restriction and
   * prolongation between them are defined in regridOperators, when the multigrid operator is registered. Empty inputs
   * clear the multigrid levels.
   * @param[in] a_mgGrids   Grids on each multigrid level. a_mgGrids[lvl][0] must be the grids on AMR level lvl.
   * @param[in] a_mgDomains Domains on each multigrid level, with the same indexing as a_mgGrids.
   */
  void
  defineMultigridLevels(const Vector<Vector<DisjointBoxLayout>>& a_mgGrids,
                        const Vector<Vector<ProblemDomain>>&     a_mgDomains);

  /**
   * @brief Define the state redistribution, if the operator is registered.
   * @details Called after regridOperators, with the cell masks of the realm. The neighbourhoods depend on all levels,
   * so the operator is rebuilt on every regrid.
   * @param[in] a_coveredByFiner  Cells covered by the finer level, with EBStateRedistribution::s_numGhost ghost cells.
   * Not used if the operator is not registered.
   * @param[in] a_coarseFineGhost Cells inside the domain but outside the grids of each level, with
   * EBStateRedistribution::s_numGhost ghost cells. Not used if the operator is not registered.
   */
  void
  defineStateRedistribution(const Vector<RefCountedPtr<LevelData<BaseFab<bool>>>>& a_coveredByFiner,
                            const Vector<RefCountedPtr<LevelData<BaseFab<bool>>>>& a_coarseFineGhost);

  /**
   * @brief Register an AMR operator
   * @param[in] a_operator Operator name
   * @details Issues run-time error if a_operator can't be recognized
   */
  void
  registerOperator(const std::string& a_operator);

  /**
   * @brief Query if an AMR operator has been registered
   * @param[in] a_operator operator name
   * @return True if operator has been registered and false otherwise
   */
  bool
  queryOperator(const std::string& a_operator) const;

  /**
   * @brief Return the EB index space
   * @return E b index space
   */
  const RefCountedPtr<EBIndexSpace>&
  getEBIndexSpace() const;

  /**
   * @brief Get refinement ratios
   * @return Returns m_refinementRatios
   */
  const Vector<int>&
  getRefinementRatios() const;

  /**
   * @brief Returns resolutions
   * @return Returns m_dx
   */
  const Vector<RealVect>&
  getDx() const;

  /**
   * @brief Get AMR grids
   * @return Immutable m_grids
   */
  const Vector<DisjointBoxLayout>&
  getGrids() const;

  /**
   * @brief Get problem domains
   * @return Returns m_domains
   */
  const Vector<ProblemDomain>&
  getDomains() const;

  /**
   * @brief Get EBIS layout
   * @return Immutable m_ebislayout
   */
  const Vector<EBISLayout>&
  getEBISLayout() const;

  /**
   * @brief Get EBLevelGrids
   * @return E b level grid
   */
  const Vector<RefCountedPtr<EBLevelGrid>>&
  getEBLevelGrid() const;

  /**
   * @brief Get coarsened fine grids
   * @return E b level grid co fi
   */
  const Vector<RefCountedPtr<EBLevelGrid>>&
  getEBLevelGridCoFi() const;

  /**
   * @brief Get the multigrid levels.
   * @details Entry [lvl][0] is AMR level lvl, and entry [lvl][k+1] is a factor 2 coarsening of entry [lvl][k]. AMR
   * level 0 holds the levels coarser than itself, down to the coarsest bottom domain registered on the realm. A finer
   * AMR level with a refinement ratio larger than 2 to the next coarser AMR level holds one intermediate level. Any
   * other AMR level holds only itself.
   * @return The multigrid levels under each AMR level.
   */
  const Vector<Vector<RefCountedPtr<EBLevelGrid>>>&
  getMultigridLevelGrids() const;

  /**
   * @brief Get the coarse averaging between consecutive multigrid levels.
   * @details Entry [lvl][k] averages from multigrid level k onto multigrid level k+1 under AMR level lvl. Defined when
   * the multigrid operator is registered.
   * @return The coarse averaging of each multigrid level pair.
   */
  const Vector<Vector<RefCountedPtr<EBCoarAve>>>&
  getMultigridCoarseAverage() const;

  /**
   * @brief Get the finer VoFs of the coarse VoFs of the coarsened fine grids.
   * @details Entry [lvl] lives on getEBLevelGridCoFi()[lvl], for lvl smaller than the finest level. For every irregular
   * cell whose finer cells all lie in the finer EBISBox, it holds the VoFs on level lvl+1 that coarsen to each coarse
   * VoF, in the order of EBISLayout::refine.
   * @return The finer-VoF lists of each AMR level pair.
   */
  const Vector<RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>>&
  getFinerVoFs() const;

  /**
   * @brief Get the finer VoFs of the coarse VoFs of the coarsened grids between consecutive multigrid levels.
   * @details Entry [lvl][k] lives on getMultigridLevelGrids()[lvl][k] coarsened by 2 and holds the VoFs on multigrid
   * level k under AMR level lvl, as getFinerVoFs() does for AMR levels. Defined when the multigrid operator is
   * registered.
   * @return The finer-VoF lists of each multigrid level pair.
   */
  const Vector<Vector<RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>>>&
  getMultigridFinerVoFs() const;

  /**
   * @brief Get the multigrid restriction between AMR levels.
   * @details Entry [lvl] restricts from AMR level lvl onto getEBLevelGridCoFi()[lvl-1], for lvl > 0. Defined when the
   * multigrid operator is registered.
   * @return The restriction of each AMR level pair.
   */
  const Vector<RefCountedPtr<EBMGRestrict>>&
  getMultigridRestriction() const;

  /**
   * @brief Get the multigrid prolongation between AMR levels.
   * @details Entry [lvl] prolongs from AMR level lvl-1 onto AMR level lvl, for lvl > 0. Defined when the multigrid
   * operator is registered.
   * @return The prolongation of each AMR level pair.
   */
  const Vector<RefCountedPtr<EBMGProlong>>&
  getMultigridProlongation() const;

  /**
   * @brief Get the restriction between consecutive multigrid levels.
   * @details Entry [lvl][k] restricts from multigrid level k onto multigrid level k+1 under AMR level lvl. Defined when
   * the multigrid operator is registered.
   * @return The restriction of each multigrid level pair.
   */
  const Vector<Vector<RefCountedPtr<EBMGRestrict>>>&
  getMultigridLevelRestriction() const;

  /**
   * @brief Get the prolongation between consecutive multigrid levels.
   * @details Entry [lvl][k] prolongs from multigrid level k+1 onto multigrid level k under AMR level lvl. Defined when
   * the multigrid operator is registered.
   * @return The prolongation of each multigrid level pair.
   */
  const Vector<Vector<RefCountedPtr<EBMGProlong>>>&
  getMultigridLevelProlongation() const;

  /**
   * @brief Get refined grids
   * @return E b level grid fi co
   */
  const Vector<RefCountedPtr<EBLevelGrid>>&
  getEBLevelGridFiCo() const;

  /**
   * @brief Return VoF iterators covering all cut-cells (singly- and multiply-cut) in each grid patch.
   * @details For a pass that covers only multiply-cut cells, use getMultiCutVofIterator instead.
   * @return m_vofIter (which is, in fact, mutable)
   */
  Vector<RefCountedPtr<LayoutData<VoFIterator>>>&
  getVofIterator() const;

  /**
   * @brief Return the faces of the cut cells in each grid patch and its first layer of ghost cells.
   * @details Components 2*dir and 2*dir + 1 hold the faces on the low and high side in direction dir, as
   * EBISBox::getFaces returns them, domain boundary faces included. Only built if the operator s_cut_cell_faces is
   * registered.
   * @return m_cutCellFaces
   */
  const Vector<RefCountedPtr<LayoutData<BaseIVFAB<FaceStencil>>>>&
  getCutCellFaces() const;

  /**
   * @brief Return vof iterator for iterating over multiply-cut cells only (cells with more than one VoF)
   * @return m_multiCutVofIter (which is, in fact, mutable)
   */
  Vector<RefCountedPtr<LayoutData<VoFIterator>>>&
  getMultiCutVofIterator() const;

  /**
   * @brief Return face iterators over cut-cell faces in each valid grid box (FaceStop::SurroundingWithBoundary).
   * @details Each entry is an array of SpaceDim FaceIterators, one per coordinate direction.
   * Domain boundary faces are included. For cell-to-face averaging that excludes domain boundary faces,
   * use getFaceIteratorNoBoundary instead.
   * @return m_faceIter (which is, in fact, mutable)
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getFaceIterator() const;

  /**
   * @brief Return face iterators over cut-cell faces in each valid grid box (FaceStop::SurroundingNoBoundary).
   * @details Each entry is an array of SpaceDim FaceIterators, one per coordinate direction.
   * Domain boundary faces are excluded. Intended for cell-to-face averaging where domain boundary faces
   * are fixed up separately.
   * @return m_faceIterNoBoundary (which is, in fact, mutable)
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getFaceIteratorNoBoundary() const;

  /**
   * @brief Return per-direction face iterators covering cut-cell faces that reach into the tangential ghost layer.
   * @details Each entry is an array of SpaceDim FaceIterators, one per coordinate direction.
   * For the iterator in direction dir, the underlying IVS covers irregular cells in a box grown by 1
   * in the two directions tangential to dir; the dir extent stays at the valid box. Domain boundary
   * faces are excluded (FaceStop::SurroundingNoBoundary). Callers require at least 1 ghost layer in
   * cell data. For faces strictly inside the valid box, use getFaceIterator instead.
   * @return m_faceIterTanGhost (which is, in fact, mutable)
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getFaceIteratorWithTangentialGhosts() const;

  /**
   * @brief Return face iterators restricted to multiply-cut faces in each valid grid box.
   * @details Each entry is an array of SpaceDim FaceIterators, one per coordinate direction.
   * Only faces that abut at least one multiply-cut cell (cells with more than one VoF) are
   * iterated. Faces are enumerated with FaceStop::SurroundingNoBoundary. Used as a second
   * pass after a box loop over getSingleValuedFAB to avoid double-processing singly-cut faces.
   * @return m_multiCutFaceIter (which is, in fact, mutable)
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getMultiCutFaceIterator() const;

  /**
   * @brief Return face iterators over the domain faces on one side of the domain, in each valid grid box.
   * @details Each entry is an array of SpaceDim FaceIterators, one per coordinate direction. The iterator in direction
   * dir visits the domain faces (FaceStop::AllBoundaryOnly) of the cells in the valid box that lie next to the a_side
   * domain side in that direction, including faces of regular cells. It is empty for boxes that do not touch that side.
   * @param[in] a_side Domain side
   * @return m_domainFaceIterLo or m_domainFaceIterHi (which are, in fact, mutable)
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getDomainFaceIterator(const Side::LoHiSide a_side) const;

  /**
   * @brief Return face iterators over the domain faces on one side of the domain, in each grid box grown by one cell in
   * the tangential directions.
   * @details As getDomainFaceIterator, but the iterator in direction dir also visits the domain faces of the cells in
   * the first tangential ghost layer, i.e. the cell strip is the valid box grown by one cell in the directions
   * tangential to dir and restricted to the domain.
   * @param[in] a_side Domain side
   * @return m_domainFaceIterTanGhostLo or m_domainFaceIterTanGhostHi (which are, in fact, mutable)
   */
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>&
  getDomainFaceIteratorWithTangentialGhosts(const Side::LoHiSide a_side) const;

  /**
   * @brief Get objects for interpolation from cell centers to centroids.
   * @return Cell centroid interpolation
   */
  const Vector<RefCountedPtr<CellCentroidInterpolation>>&
  getCellCentroidInterpolation() const;

  /**
   * @brief Get objects for interpolation from cell centers to EB centroids
   * @return E b centroid interpolation
   */
  const Vector<RefCountedPtr<EBCentroidInterpolation>>&
  getEBCentroidInterpolation() const;

  /**
   * @brief Get objects for computing non-conservative divergences.
   * @return Non conservative divergence
   */
  const Vector<RefCountedPtr<EBNonConservativeDivergence>>&
  getNonConservativeDivergence() const;

  /**
   * @brief Get gradient object
   * @return Gradient op
   */
  const Vector<RefCountedPtr<EBGradient>>&
  getGradientOp() const;

  /**
   * @brief Get particle-mesh operator
   * @return Particle mesh
   */
  EBAMRParticleMesh&
  getParticleMesh() const;

  /**
   * @brief Get the surface deposition operator
   * @return Surface deposition
   */
  EBAMRSurfaceDeposition&
  getSurfaceDeposition() const;

  /**
   * @brief Get coarsening operators
   * @return Coarse average
   */
  Vector<RefCountedPtr<EBCoarAve>>&
  getCoarseAverage() const;

  /**
   * @brief Get deposition operator
   * @return E b coarse fine particle mesh
   */
  Vector<RefCountedPtr<EBCoarseFineParticleMesh>>&
  getEBCoarseFineParticleMesh() const;

  /**
   * @brief Get multigrid interpolator
   * @return Multigrid interpolator
   */
  Vector<RefCountedPtr<EBMultigridInterpolator>>&
  getMultigridInterpolator() const;

  /**
   * @brief Get ghost cell interpolation utility
   * @return Ghost cell interpolator
   */
  Vector<RefCountedPtr<EBGhostCellInterpolator>>&
  getGhostCellInterpolator() const;

  /**
   * @brief Get piecewise linear ghost cell interpolation utility
   * @return Fine interp
   */
  Vector<RefCountedPtr<EBCoarseToFineInterp>>&
  getFineInterp() const;

  /**
   * @brief Get flux register utility
   * @return Flux register
   */
  Vector<RefCountedPtr<EBReflux>>&
  getFluxRegister() const;

  /**
   * @brief Get the redistribution operators
   * @return Redistribution operators on all levels
   */
  Vector<RefCountedPtr<EBMassRedistribution>>&
  getMassRedistributionOp() const;

  /**
   * @brief Get the state redistribution operator
   * @return State redistribution on all levels
   */
  const RefCountedPtr<EBStateRedistribution>&
  getStateRedistribution() const;

  /**
   * @brief Get level-set function
   * @return Levelset
   */
  const EBAMRFAB&
  getLevelset() const;

  /**
   * @brief Get the regular-cell mask (value 1 in regular cells, 0 elsewhere).
   * @return m_regularCells
   */
  const EBAMRCellData&
  getRegularCells() const;

  /**
   * @brief Get the covered-cell mask (value 1 in covered cells, 0 elsewhere).
   * @return m_coveredCells
   */
  const EBAMRCellData&
  getCoveredCells() const;

  /**
   * @brief Get the non-covered-cell mask (value 1 in regular/irregular cells, 0 in covered cells).
   * @return m_notCoveredCells
   */
  const EBAMRCellData&
  getNotCoveredCells() const;

  /**
   * @brief Get the irregular-cell mask (value 1 in irregular/cut cells, 0 elsewhere).
   * @return m_irregularCells
   */
  const EBAMRCellData&
  getIrregularCells() const;

  /**
   * @brief Get the per-band-cell surface data used by mirrored deposition.
   * @details Empty unless the s_mirror_deposition operator was registered. Component layout is in
   * CD_MirrorDeposition.H.
   * @return m_mirrorSurfaceData
   */
  const EBAMRCellData&
  getMirrorSurfaceData() const;

  /**
   * @brief Get, per level, whether that level has any cut cell anywhere in the domain.
   * @details All-reduced, so the answer is the same on every rank. Nonzero means the level has cut cells.
   * @return m_mirrorHasCutCells
   */
  const Vector<int>&
  getMirrorHasCutCells() const;

protected:
  /**
   * @brief True if things on this phase can be defined. False otherwise. Only used internally.
   */
  bool m_isDefined;

  /**
   * @brief Relic of an ancient past. Always true.
   */
  bool m_hasEbCf;

  /**
   * @brief Profile or not
   */
  bool m_profile;

  /**
   * @brief Verbose or not
   */
  bool m_verbose;

  /**
   * @brief Whether mirrored deposition fits a shape operator, or settles for a plane mirror.
   * @details Optional, read from PhaseRealm.mirror_curvature_correction and defaulting to true. With it false the
   * curvature fit is skipped entirely and the shape operator stays zero, which degrades mirrored deposition to a
   * plane mirror -- reflect() needs no special case for that, since a zero shape operator already collapses the
   * patch normal to n_c and the Jacobian to one.
   * @details It exists to answer whether the correction earns its cost on a given geometry, and the answer is not
   * obviously yes or no. On a rod dielectric it moved individual cut cells by up to a factor of three, always
   * upwards when disabled, because a convex surface has J < 1 and a plane mirror does not down-weight the image.
   * On a gently curved surface the effect is small. Measure before deciding.
   */
  bool m_mirrorCurvatureCorrection;

  /**
   * @brief Finest grid level
   */
  int m_finestLevel;

  /**
   * @brief Number of ghost cells in data holders
   */
  int m_numGhostCells;

  /**
   * @brief Number of ghost cells in EBLevelGrid/EBISLayout/EBISBox
   */
  int m_numEbGhostsCells;

  /**
   * @brief Number of ghost cells in level-set function (on the mesh)
   */
  int m_numLsfGhostCells;

  /**
   * @brief Radius of the mass redistribution and of the non-conservative divergence, in cells.
   * @details Always 1. EBMassRedistribution and EBNonConservativeDivergence take a radius, but they have not been
   * verified or validated for radii larger than 1 (mass redistribution is known to lose mass across refinement ratio 4
   * with radius 2).
   */
  static constexpr int s_redistributionRadius = 1;

  /**
   * @brief State redistribution: order of the reconstruction
   */
  int m_srdOrder;

  /**
   * @brief State redistribution: target volume fraction
   */
  Real m_srdTargetVolFrac;

  /**
   * @brief Multigrid interpolator order
   */
  int m_multigridInterpolationOrder;

  /**
   * @brief Multigrid interpolator radius
   */
  int m_multigridInterpolationRadius;

  /**
   * @brief Multigrid interpolator weight (for least squares)
   */
  int m_multigridInterpolationWeight;

  /**
   * @brief Lower-left corner of computational domain
   */
  RealVect m_probLo;

  /**
   * @brief Cell-center to cell-centroid interpolation method.
   */
  CellCentroidInterpolation::Type m_cellCentroidInterpolationType;

  /**
   * @brief Cell-center to cell-centroid interpolation method.
   */
  EBCentroidInterpolation::Type m_ebCentroidInterpolationType;

  /**
   * @brief Grid resolutions
   */
  Vector<RealVect> m_dx;

  /**
   * @brief Refinement ratios between levels
   */
  Vector<int> m_refinementRatios;

  /**
   * @brief EB index space
   */
  RefCountedPtr<EBIndexSpace> m_ebis;

  /**
   * @brief Implicit/SD function
   */
  RefCountedPtr<BaseIF> m_baseif;

  /**
   * @brief Operator map for checking which ones are registered
   */
  std::map<std::string, bool> m_operatorMap;

  /**
   * @brief AMR grids
   */
  Vector<DisjointBoxLayout> m_grids;

  /**
   * @brief Problem domains
   */
  Vector<ProblemDomain> m_domains;

  /**
   * @brief EBIS layouts
   */
  Vector<EBISLayout> m_ebisl;

  /**
   * @brief EB level grids
   */
  Vector<RefCountedPtr<EBLevelGrid>> m_eblg;

  /**
   * @brief Coarsened fine-level EB grids.
   * @details m_eblgCoFi[lvl] holds the grids on level lvl that are a coarsening of the grids on lvl+1
   */
  Vector<RefCountedPtr<EBLevelGrid>> m_eblgCoFi;

  /**
   * @brief Multigrid levels under each AMR level.
   * @details m_mgLevelGrids[lvl][0] is AMR level lvl, and m_mgLevelGrids[lvl][k+1] is m_mgLevelGrids[lvl][k]
   * coarsened by 2.
   */
  Vector<Vector<RefCountedPtr<EBLevelGrid>>> m_mgLevelGrids;

  /**
   * @brief Coarsened grids between consecutive multigrid levels.
   * @details m_mgLevelGridsCoFi[lvl][k] is m_mgLevelGrids[lvl][k] coarsened by 2.
   */
  Vector<Vector<RefCountedPtr<EBLevelGrid>>> m_mgLevelGridsCoFi;

  /**
   * @brief Coarse averaging between consecutive multigrid levels.
   * @details m_mgCoarAve[lvl][k] averages from m_mgLevelGrids[lvl][k] onto m_mgLevelGrids[lvl][k+1].
   */
  Vector<Vector<RefCountedPtr<EBCoarAve>>> m_mgCoarAve;

  /**
   * @brief Finer VoFs of the coarse VoFs of the coarsened fine grids.
   * @details m_finerVoFs[lvl] lives on m_eblgCoFi[lvl] and holds the VoFs on level lvl+1 that coarsen to its irregular
   * VoFs.
   */
  Vector<RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>> m_finerVoFs;

  /**
   * @brief Finer VoFs of the coarse VoFs of the coarsened grids between consecutive multigrid levels.
   * @details m_mgFinerVoFs[lvl][k] lives on m_mgLevelGridsCoFi[lvl][k] and holds the VoFs on m_mgLevelGrids[lvl][k]
   * that coarsen to its irregular VoFs.
   */
  Vector<Vector<RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>>> m_mgFinerVoFs;

  /**
   * @brief Multigrid restriction between AMR levels.
   * @details m_mgRestrict[lvl] restricts from m_eblg[lvl] onto m_eblgCoFi[lvl-1].
   */
  Vector<RefCountedPtr<EBMGRestrict>> m_mgRestrict;

  /**
   * @brief Multigrid prolongation between AMR levels.
   * @details m_mgProlong[lvl] prolongs from m_eblg[lvl-1] onto m_eblg[lvl].
   */
  Vector<RefCountedPtr<EBMGProlong>> m_mgProlong;

  /**
   * @brief Restriction between consecutive multigrid levels.
   * @details m_mgLevelRestrict[lvl][k] restricts from m_mgLevelGrids[lvl][k] onto m_mgLevelGrids[lvl][k+1].
   */
  Vector<Vector<RefCountedPtr<EBMGRestrict>>> m_mgLevelRestrict;

  /**
   * @brief Prolongation between consecutive multigrid levels.
   * @details m_mgLevelProlong[lvl][k] prolongs from m_mgLevelGrids[lvl][k+1] onto m_mgLevelGrids[lvl][k].
   */
  Vector<Vector<RefCountedPtr<EBMGProlong>>> m_mgLevelProlong;

  /**
   * @brief Coarsened fine-level EB grids.
   * @details m_eblgFiCo[lvl] holds the refinement of the grids on level lvl-1
   */
  Vector<RefCountedPtr<EBLevelGrid>> m_eblgFiCo;

  /**
   * @brief Filler-mode index space whose layouts are copied from this realm's levels instead of generated.
   * @details m_eblgFiCo is defined through it, so the fine geometry is copied onto the coarse layout at fine
   * resolution. Its filler reads this realm's level grids when a layout is filled, so a layout of it is valid only
   * until the next regrid, when the index space is rebuilt.
   */
  RefCountedPtr<EBIndexSpace> m_ebisFiCo;

  /**
   * @brief Cells of m_eblgFiCo, valid and ghost, that hold geometry copied from the finer level.
   * @details Entry lvl+1 lives on m_eblgFiCo[lvl+1], with its ghost cells, and is true in the cells of level lvl+1.
   * The geometry of every other cell of m_eblgFiCo carries no meaning. Only the consumers' assertions read it, so it is
   * built in DEBUG builds only, and is null otherwise and on level 0.
   */
  Vector<RefCountedPtr<LevelData<BaseFab<bool>>>> m_fiCoFineCells;

  /**
   * @brief Level lvl coarsened by 2, for levels whose coarser level is 4 times coarser (null otherwise).
   * @details Source of the half-resolution layout that coarsening the copied geometry by 4 steps through.
   */
  Vector<RefCountedPtr<EBLevelGrid>> m_eblgFineHalf;

  /**
   * @brief Level-set function
   */
  EBAMRFAB m_levelset;

  /**
   * @brief Cell mask with value 1 in regular cells and 0 elsewhere.
   */
  EBAMRCellData m_regularCells;

  /**
   * @brief Cell mask with value 1 in covered cells and 0 elsewhere.
   */
  EBAMRCellData m_coveredCells;

  /**
   * @brief Cell mask with value 1 in non-covered (regular and irregular) cells and 0 in covered cells.
   */
  EBAMRCellData m_notCoveredCells;

  /**
   * @brief Cell mask with value 1 in irregular (cut) cells and 0 elsewhere.
   */
  EBAMRCellData m_irregularCells;

  /**
   * @brief Per-band-cell local surface patch used by mirrored deposition: (status, x_c, n_c, S_c).
   * @details Eight components in 2-D, thirteen in 3-D; the layout is defined by CD_MirrorDeposition.H. Regrid
   * lifetime, so not mutable -- the m_irregularCells convention. Only built when the s_mirror_deposition operator is
   * registered, because it is not cheap: at the shipped defaults it costs roughly 430 MB per level, per phase, per
   * realm, against 131 MB for the four cell masks together.
   */
  EBAMRCellData m_mirrorSurfaceData;

  /**
   * @brief Per level, whether the level has any cut cell ANYWHERE in the domain.
   * @details All-reduced across ranks, and that is load-bearing rather than tidy: the mirror pass early-outs on this,
   * and the pass contains a collective remap, so a per-rank answer would deadlock the ranks that disagree.
   * @details Held as int rather than bool because Chombo's Vector<T>::operator[] returns T&, which the
   * std::vector<bool> proxy specialization cannot provide -- Vector<bool> does not compile.
   */
  Vector<int> m_mirrorHasCutCells;

  /**
   * @brief Mirror deposition: band half-width in cells.
   */
  int m_mirrorBandRadius;

  /**
   * @brief Mirror deposition: smallest permitted eigenvalue ratio of U^T U in the shape-operator fit.
   */
  Real m_mirrorConditionTolerance;

  /**
   * @brief Mirror deposition: largest permitted dimensionless residual of the shape-operator fit.
   */
  Real m_mirrorCreaseTolerance;

  /**
   * @brief Cut-cell iterator (all irregular cells)
   */
  mutable Vector<RefCountedPtr<LayoutData<VoFIterator>>> m_vofIter;

  /**
   * @brief Faces of the cut cells in each grid patch and its first layer of ghost cells.
   * @details Components 2*dir and 2*dir + 1 hold the faces on the low and high side in direction dir.
   */
  Vector<RefCountedPtr<LayoutData<BaseIVFAB<FaceStencil>>>> m_cutCellFaces;

  /**
   * @brief Cut-cell iterator restricted to multiply-cut cells (cells with more than one VoF)
   */
  mutable Vector<RefCountedPtr<LayoutData<VoFIterator>>> m_multiCutVofIter;

  /**
   * @brief Face iterators over cut-cell faces in the valid box (FaceStop::SurroundingWithBoundary).
   */
  mutable Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>> m_faceIter;

  /**
   * @brief Face iterators over cut-cell faces in the valid box (FaceStop::SurroundingNoBoundary).
   * @details Domain boundary faces are excluded. Use this for cell-to-face averaging where boundary
   * faces are fixed up separately. See getFaceIteratorNoBoundary.
   */
  mutable Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>> m_faceIterNoBoundary;

  /**
   * @brief Per-direction face iterators covering cut-cell faces that reach into the tangential ghost layer.
   * @details For the iterator in direction dir, the IVS covers irregular cells in a box grown by 1
   * in the two directions tangential to dir; the dir extent stays at the valid-box boundary.
   * Domain boundary faces are excluded (FaceStop::SurroundingNoBoundary).
   */
  mutable Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>> m_faceIterTanGhost;

  /**
   * @brief Face iterators over multiply-cut faces in each valid grid box (SurroundingNoBoundary stop criterion)
   */
  mutable Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>> m_multiCutFaceIter;

  /**
   * @brief Face iterators over the low-side domain faces of each valid grid box (AllBoundaryOnly stop criterion)
   */
  mutable Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>> m_domainFaceIterLo;

  /**
   * @brief Face iterators over the high-side domain faces of each valid grid box (AllBoundaryOnly stop criterion)
   */
  mutable Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>> m_domainFaceIterHi;

  /**
   * @brief Face iterators over the low-side domain faces of each grid box grown by one cell in the tangential
   * directions
   */
  mutable Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>> m_domainFaceIterTanGhostLo;

  /**
   * @brief Face iterators over the high-side domain faces of each grid box grown by one cell in the tangential
   * directions
   */
  mutable Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>> m_domainFaceIterTanGhostHi;

  /**
   * @brief Coarsening operator
   */
  mutable Vector<RefCountedPtr<EBCoarAve>> m_coarAve;

  /**
   * @brief Multigrid interpolation utility
   */
  mutable Vector<RefCountedPtr<EBMultigridInterpolator>> m_multigridInterpolator;

  /**
   * @brief Ghost cell interpolation utility
   */
  mutable Vector<RefCountedPtr<EBGhostCellInterpolator>> m_ghostCellInterpolator;

  /**
   * @brief Regridding utility (for filling new grid patches)
   */
  mutable Vector<RefCountedPtr<EBCoarseToFineInterp>> m_ebFineInterp;

  /**
   * @brief Flux register utility
   */
  mutable Vector<RefCountedPtr<EBReflux>> m_ebReflux;

  /**
   * @brief Redistribution utilities
   */
  mutable Vector<RefCountedPtr<EBMassRedistribution>> m_massRedistributionOp;

  /**
   * @brief State redistribution on all levels
   */
  RefCountedPtr<EBStateRedistribution> m_stateRedistribution;

  /**
   * @brief Gradient operator
   */
  mutable Vector<RefCountedPtr<EBGradient>> m_gradientOp;

  /**
   * @brief For doing particle-mesh operations
   */
  mutable EBAMRParticleMesh m_particleMesh;

  /**
   * @brief For doing particle deposition onto surfaces
   */
  mutable EBAMRSurfaceDeposition m_surfaceDeposition;

  /**
   * @brief For interpolating data from cell centers to cell centroids.
   */
  mutable Vector<RefCountedPtr<CellCentroidInterpolation>> m_cellCentroidInterpolation;

  /**
   * @brief For interpolating data from cell centers to EB centroids.
   */
  mutable Vector<RefCountedPtr<EBCentroidInterpolation>> m_ebCentroidInterpolation;

  /**
   * @brief For computing non-conservative divergences
   */
  mutable Vector<RefCountedPtr<EBNonConservativeDivergence>> m_nonConservativeDivergence;

  /**
   * @brief Define EBLevelGrids
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineEBLevelGrid(const int a_lmin);

  /**
   * @brief Define the refined coarse grids m_eblgFiCo, with geometry copied from the finer level.
   * @details m_eblgFiCo[lvl+1] has the layout of level lvl refined by the refinement ratio, so it shares DataIndex with
   * level lvl. Its graph and data are copied from level lvl+1 through the filler-mode index space m_ebisFiCo; they
   * are meaningful only in the cells of level lvl+1, which m_fiCoFineCells marks. Its ghost cells reach as far as the
   * refined coarse cells that the gradient stencils and the mass redistribution use.
   */
  void
  defineEBLevelGridFiCo();

  /**
   * @brief Filler of m_ebisFiCo: copy the graph and data of the realm level on a_domain onto a_grids.
   * @details Each box is classified from the source boxes first. A box that receives no source cell is set all
   * covered, a box that lies entirely in all-regular source boxes is set all regular, and only the other boxes receive
   * the copied graph. The data is then built over the graph and copied.
   * @param[out] a_graph      Graph over a_grids.
   * @param[out] a_data       Data over a_grids.
   * @param[in]  a_grids      Grids.
   * @param[in]  a_domain     Domain. Must be the domain of a realm level, or of a level in m_eblgFineHalf.
   * @param[in]  a_graphGhost Ghost cells of the graph.
   * @param[in]  a_dataGhost  Ghost cells of the data.
   */
  void
  fillCopiedLayout(LevelData<EBGraph>&      a_graph,
                   LevelData<EBData>&       a_data,
                   const DisjointBoxLayout& a_grids,
                   const ProblemDomain&     a_domain,
                   const int                a_graphGhost,
                   const int                a_dataGhost) const;

  /**
   * @brief Define vof iterators
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineVofIterator(const int a_lmin);

  /**
   * @brief Define coarsening utility
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineEBCoarAve(const int a_lmin);

  /**
   * @brief Define the coarse averaging between consecutive multigrid levels.
   */
  void
  defineMultigridCoarseAverage();

  /**
   * @brief Define the restriction and prolongation between consecutive multigrid levels.
   */
  void
  defineMultigridLevelTransfer();

  /**
   * @brief Define the finer-VoF lists of the coarsened fine grids.
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineFinerVoFs(const int a_lmin);

  /**
   * @brief Define the finer-VoF lists of the coarsened grids between consecutive multigrid levels.
   */
  void
  defineMultigridFinerVoFs();

  /**
   * @brief Fill the finer-VoF lists of one pair of grids.
   * @details Covers the irregular cells whose finer cells all lie in the finer EBISBox: the coarsened grids, and the
   * ghost cells around them as far as the finer EB ghost cells reach. The lists come from the finer graph's coarsening
   * links (VofUtils::getFinerVoFs).
   * @param[out] a_finerVoFs Finer-VoF lists, defined on the coarsened grids.
   * @param[in]  a_eblgCoFi  Coarsened fine grids.
   * @param[in]  a_eblgFine  Fine grids.
   * @param[in]  a_refRat    Refinement ratio between the two.
   */
  void
  fillFinerVoFs(LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs,
                const EBLevelGrid&                       a_eblgCoFi,
                const EBLevelGrid&                       a_eblgFine,
                const int                                a_refRat) const;

  /**
   * @brief Define multigrid interpolation utility
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineEBMultigrid(const int a_lmin);

  /**
   * @brief Define regrid utility
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineFillPatch(const int a_lmin);

  /**
   * @brief Define ghost cell interpolation utility
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineEBCoarseToFineInterp(const int a_lmin);

  /**
   * @brief Define multigrid injection utility
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineMultigridInjection(const int a_lmin);

  /**
   * @brief Define flux register utility
   * @param[in] a_lmin Coarsest grid level that changes
   * @param[in] a_regsize Description
   */
  void
  defineFluxReg(const int a_lmin, const int a_regsize);

  /**
   * @brief Define operator redistribution utility
   * @param[in] a_lmin Coarsest grid level that changes
   * @param[in] a_regsize Description
   */
  void
  defineMassRedistOper(const int a_lmin, const int a_regsize);

  /**
   * @brief Define operator redistribution utility
   * @param[in] a_lmin Coarsest grid level that changes
   * @param[in] a_regsize Description
   */
  void
  defineFineToCoarRedistOper(const int a_lmin, const int a_regsize);

  /**
   * @brief Define operator redistribution utility
   * @param[in] a_lmin Coarsest grid level that changes
   * @param[in] a_regsize Description
   */
  void
  defineCoarToFineRedistOper(const int a_lmin, const int a_regsize);

  /**
   * @brief Define operator redistribution utility
   * @param[in] a_lmin Coarsest grid level that changes
   * @param[in] a_regsize Description
   */
  void
  defineCoarToCoarRedistOper(const int a_lmin, const int a_regsize);

  /**
   * @brief Define particle mesh operator.
   */
  void
  defineParticleMesh();

  /**
   * @brief Build the per-band-cell surface data used by mirrored cut-cell deposition.
   * @details Runs three passes over each level: seed the cut cells with a boundary centroid and normal, fit the
   * shape operator over the 5^D neighbourhood, then extend the result outwards to the band by Euclidean-nearest
   * assignment. An exchange separates each pass from the next, and the ORDER MATTERS -- passes B and C read their
   * neighbours from the FIELD rather than from EBISBox, which is what makes a cut cell no box on this level owns
   * read back as Status::None instead of silently contributing stale geometry. See the implementation.
   * @details The seed geometry comes from EBISBox by default. It can instead be taken from the implicit function --
   * normal from the gradient, centroid by one Newton step onto phi = 0 -- which is roughly four orders of magnitude
   * more accurate on a sphere but costs O(2*SpaceDim) evaluations of BaseIF::value per cut cell per regrid. The
   * switch is the compile-time constant useImplicitFunctionGeometry at the top of the implementation, which also
   * carries the measured accuracy table and the reasoning. Whichever source is used is reported at m_verbose,
   * including the case where the implicit function was wanted but the realm has none.
   * @details Does nothing unless the s_mirror_deposition operator is registered on this realm and phase, so realms
   * that never mirror pay neither the memory nor the passes.
   * @note Requires AmrMesh.eb_ghost >= 2, so that EBISBox is valid over the 5^D curvature-fit stencil, and
   * AmrMesh.num_ghost >= AmrMesh.mirror_band_radius, so that the exchange can deliver the cut-cell data the band
   * reads. These are independent requirements on independent quantities -- eb_ghost sizes the region over which
   * geometric data is valid, num_ghost sizes the DATA -- and deriving one from the other has been a recurring
   * mistake. Both are checked at define time and abort by name.
   * @param[in] a_lmin Coarsest level that changed.
   */
  void
  defineMirrorSurfaceData(const int a_lmin);

  /**
   * @brief Define gradient stencils
   * @param[in] a_lmin Description
   */
  void
  defineGradSten(const int a_lmin);

  /**
   * @brief Define data recentering stencils
   */
  void
  defineIrregSten();

  /**
   * @brief Define non-conservative divergence stencils
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineNonConservativeDivergence(const int a_lmin);

  /**
   * @brief Store the faces of the cut cells in each grid patch and its first layer of ghost cells.
   * @details Only done if the operator s_cut_cell_faces is registered.
   * @param[in] a_lmin Coarsest grid level that changes
   */
  void
  defineCutCellFaces(const int a_lmin);

  /**
   * @brief Put the level-set on the mesh
   * @param[in] a_lmin Coarsest grid level that changes
   * @param[in] a_numGhost Description
   */
  void
  defineLevelSet(const int a_lmin, const int a_numGhost);

  /**
   * @brief Define the regular/covered/irregular cell masks.
   * @details Each mask is a cell-centered field that is 1 in cells of the corresponding type and 0
   * elsewhere. The masks are built geometrically from the EBISBox and let kernels replace per-cell
   * EBISBox::isRegular/isCovered queries (which are not inlinable) with a vectorizable mask load.
   * @param[in] a_lmin     Coarsest grid level that changes
   * @param[in] a_numGhost Number of ghost cells
   */
  void
  defineMasks(const int a_lmin, const int a_numGhost);
};

#include <CD_NamespaceFooter.H>

#endif
