/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBGhostCellInterpolator.H
 * @brief  Declaration of a class which interpolates ghost cells across the coarse-fine interface.
 * @author Robert Marskar
 */

#ifndef CD_EBGHOSTCELLINTERPOLATOR_H
#define CD_EBGHOSTCELLINTERPOLATOR_H

// Std includes
#include <map>

// Chombo includes
#include <EBLevelGrid.H>

// Our includes
#include <CD_Location.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Class which can interpolate ghost cells across the coarse-fine interface. To select an interpolation method,
 * use the type argument.
 *
 * @details This class works by computing slopes on the coarse grid. We then interpolate within the coarse-grid cell to
 * the fine-grid ghost cell, using the computed slopes. Note that all fine-grid ghost cells are interpolated from the
 * coarse grid. Thus, this interpolator is useless for multigrid.
 */
class EBGhostCellInterpolator
{
public:
  /**
   * @brief Type of interpolation slopes supported.
   */
  enum Type
  {
    PWC,
    MinMod,
    MonotonizedCentral,
    Superbee
  };

  /**
   * @brief Weak constructor. Need to call define afterwards.
   */
  EBGhostCellInterpolator() noexcept;

  /**
   * @brief Disallowed copy constructor.
   */
  EBGhostCellInterpolator(const EBGhostCellInterpolator& a_other) = delete;

  /**
   * @brief Full constructor. Calls the define function.
   * @param[in] a_eblgFine     Fine grids
   * @param[in] a_eblgCoFi     Coarsened fine grids
   * @param[in] a_eblgCoar     Coarse grids
   * @param[in] a_ghostVector  (Minimum) number of ghost cells in input/output data.
   * @param[in] a_refRat       Refinement ratio between coarse and fine grids.
   * @param[in] a_ghostCF      Width of the ghost region to be filled. Only relevant near the EBCF.
   */
  EBGhostCellInterpolator(const EBLevelGrid& a_eblgFine,
                          const EBLevelGrid& a_eblgCoFi,
                          const EBLevelGrid& a_eblgCoar,
                          const IntVect&     a_ghostVector,
                          const int          a_refRat,
                          const int          a_ghostCF) noexcept;

  /**
   * @brief Destructor (does nothing)
   */
  virtual ~EBGhostCellInterpolator() noexcept;

  /**
   * @brief Define method. Puts object in usable state.
   * @param[in] a_eblgFine     Fine grids
   * @param[in] a_eblgCoFi     Coarsened fine grids
   * @param[in] a_eblgCoar     Coarse grids
   * @param[in] a_ghostVector  (Minimum) number of ghost cells in input/output data.
   * @param[in] a_refRat       Refinement ratio between coarse and fine grids.
   * @param[in] a_ghostCF      Width of the ghost region to be filled. Only relevant near the EBCF.
   */
  virtual void
  define(const EBLevelGrid& a_eblgFine,
         const EBLevelGrid& a_eblgCoFi,
         const EBLevelGrid& a_eblgCoar,
         const IntVect&     a_ghostVector,
         const int          a_refRat,
         const int          a_ghostCF) noexcept;

  /**
   * @brief Do inhomogeneous interpolation
   * @details This fills the fine-grid ghost cells that lie across the coarse-fine interface, interpolating them
   * from the coarse grid. The coarse data is fetched into an internal buffer on the coarsened fine grids, so
   * a_phiCoar's own ghost cells are not read and need not be valid.
   * @note This routine does not exchange, and on return a_phiFine's ghost cells are not consistent. Two
   * separate things are left to the caller. First, the ghost cells that are covered by a neighbouring patch on
   * the fine level are not part of the coarse-fine region and are never filled here. Second, some of those
   * cells are actively overwritten with interpolated values, because the interpolated region is stored as the
   * bounding box of the coarse-fine ghost cells rather than as the cell set itself, and that box spans
   * neighbour-owned cells whenever the set is not rectangular. The caller must therefore exchange a_phiFine
   * before anything reads its ghost cells.
   * @param[in,out] a_phiFine    Fine phi
   * @param[in]     a_phiCoar    Coarse phi
   * @param[in]     a_variables  Variables to interpolate
   * @param[in]     a_interpType Interp type
   */
  virtual void
  interpolate(LevelData<EBCellFAB>&       a_phiFine,
              const LevelData<EBCellFAB>& a_phiCoar,
              const Interval              a_variables,
              const Type                  a_interpType) const noexcept;

protected:
  /**
   * @brief Is defined or not
   */
  bool m_isDefined;

  /**
   * @brief Fine grids
   */
  EBLevelGrid m_eblgFine;

  /**
   * @brief Coarse grids
   */
  EBLevelGrid m_eblgCoar;

  /**
   * @brief Coarsened fine grids.
   */
  EBLevelGrid m_eblgCoFi;

  /**
   * @brief Minimum number of ghost cells in input data.
   */
  IntVect m_ghostVector;

  /**
   * @brief Refinement factor between fine and coarse level.
   */
  int m_refRat;

  /**
   * @brief Number of ghost cells to fill across coarse-fine interface.
   * @note Only applies the the cut-cells.
   */
  int m_ghostCF;

  /**
   * @brief Regular ghost regions to be interpolated.
   */
  LayoutData<std::map<std::pair<int, Side::LoHiSide>, Box>> m_regularGhostRegions;

  /**
   * @brief Copier for making copying from m_eblgCoar to m_grownCoarData go faster
   */
  Copier m_copier;

  /**
   * @brief Buffer holding the coarse-grid data on the coarsened fine grids.
   * @details This is filled by a single copyTo from the coarse level, for all the interpolated variables at
   * once. Keeping it as a member avoids rebuilding an EBCellFactory and reallocating the entire coarsened-fine
   * layout on every call. It is sized in defineBuffers, i.e. once per regrid, and holds SpaceDim components:
   * that covers the scalar and vector fields which make up every call on the hot path. The rare wider call --
   * physics plot variables, whose count is set by the user's model -- uses a local buffer instead, so the
   * resident footprint stays bounded regardless of how many plot variables a model declares.
   */
  mutable LevelData<EBCellFAB> m_coarsenedFineData;

  /**
   * @brief List of coarse-grid cells that appear through coarsening a fine-grid ghost cell
   * @details This is used to accelerate interpolation fine-grid cut-cells that are also ghost
   * cells. Doing this to avoid in-place coarsening of the fine grid ghost cell.
   */
  LayoutData<BaseIVFAB<VolIndex>> m_coarsenedFineGhosts;

  /**
   * @brief Fine-grid ghost cells on the coarse-fine interface that overlap an irregular coarse cell.
   */
  mutable LayoutData<VoFIterator> m_fineIrregCells;

  /**
   * @brief Coarse-grid cells on the caorse-side of the interface that are irregular cells.
   */
  mutable LayoutData<VoFIterator> m_coarIrregCells;

  /**
   * @brief Buffer data defined on the coarsened fine grids (over m_coarIrregCells). Used for holding slopes in the
   * coarse-grid cut-cells
   */
  mutable LayoutData<BaseIVFAB<Real>> m_coarIrregSlopes;

  /**
   * @brief Neighbors of the coarse-grid cut cells, over m_coarIrregCells.
   * @details Component 2*dir holds the neighbor across the low face in direction dir, and component 2*dir + 1 the one
   * across the high face. A stencil is empty if the cell has no single face on that side, or lies on the domain
   * boundary.
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_coarIrregNeighbors;

  /**
   * @brief Define ghost regions to be interpolated
   */
  virtual void
  defineGhostRegions() noexcept;

  /**
   * @brief Define buffers
   */
  virtual void
  defineBuffers() noexcept;

  /**
   * @brief Regular interpolation, as if the EB was not there.
   * @param[in] a_phiFine Fine-grid data
   * @param[in] a_phiCoar Coarse-grid data
   * @param[in] a_dit Grid index on the fine grid
   * @param[in] a_fineVar Fine-grid variable
   * @param[in] a_coarVar Coarse-grid variable
   * @param[in] a_interpType Interp type
   * @param[out] a_slopes Storage for the slopes, over the box of a_phiCoar and with one component
   */
  virtual void
  interpolateRegular(FArrayBox&       a_phiFine,
                     const FArrayBox& a_phiCoar,
                     const DataIndex& a_dit,
                     const int        a_fineVar,
                     const int        a_coarVar,
                     const Type       a_interpType,
                     FArrayBox&       a_slopes) const noexcept;

  /**
   * @brief Ghost cell interpolation near the EB, correcting slopes that broke in interpolateRegular.
   * @param[in] a_phiFine Fine-grid data
   * @param[in] a_phiCoar Coarse-grid data
   * @param[in] a_dit Grid index on the fine grid
   * @param[in] a_fineVar Fine-grid variable
   * @param[in] a_coarVar Coarse-grid variable
   * @param[in] a_interpType Interp type
   */
  virtual void
  interpolateIrregular(EBCellFAB&       a_phiFine,
                       const EBCellFAB& a_phiCoar,
                       const DataIndex& a_dit,
                       const int        a_fineVar,
                       const int        a_coarVar,
                       const Type       a_interpType) const noexcept;

  /**
   * @brief minmod slope function.
   * @param[in] dwl Left slope
   * @param[in] dwr Right slope
   * @return Return value
   */
  static inline Real
  minmod(const Real& dwl, const Real& dwr) noexcept;

  /**
   * @brief Superbee slope limiter.
   * @param[in] dwl Left slope
   * @param[in] dwr Right slope
   * @return Return value
   */
  static Real
  superbee(const Real& dwl, const Real& dwr) noexcept;

  /**
   * @brief Monotonized central difference slope limiter.
   * @param[in] dwl Left slope
   * @param[in] dwr Right slope
   * @return Return value
   */
  static inline Real
  monotonizedCentral(const Real& dwl, const Real& dwr) noexcept;
};

#include <CD_NamespaceFooter.H>

#endif
