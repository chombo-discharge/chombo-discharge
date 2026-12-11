/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBMassRedistribution.H
 * @brief  Declaration of a class which can perform redistribution in an EB-AMR context.
 * @author Robert Marskar
 */

#ifndef CD_EBMASSREDISTRIBUTION_H
#define CD_EBMASSREDISTRIBUTION_H

// Chombo includes
#include <EBLevelGrid.H>
#include <LevelData.H>
#include <EBCellFAB.H>
#include <BaseIVFAB.H>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Redistribution of mass from cut cells to their neighbouring cells, as in Chombo's flux redistribution.
 * @details This uses the same algorithm as the core Chombo code, but includes much faster define functions and smaller
 * memory footprint. Because this class is used in a non-subcycling context, it has way fewer bells and whistles. The
 * neighbourhoods only contain cells inside the domain, so no mass leaves through the domain boundary.
 *
 * The underlying stencils for in this class can be understood as follows: Assume that we have some quantity deltaM_i
 * that we want to redistribute from cell i to nearby cells. We fetch all cells that are within the redistribution
 * radius around this cell. If one of these cells lie on other side of the refinement boundary, we coarsen it and fetch
 * the corresponding coarse-grid cell. Likewise, if a neighborhood cell lies underneath the fine grid, we refine it and
 * redistribute to the fine grid cells. In each cut-cell we thus compute the total volume of the surrounding
 * neighborhood as
 *
 *    totalVolume = sum_(level_cells) kappa_j + 1/NrefToFine^D * sum_(fine_cells) kappa_j + Nref*ToCoar^D *
 * sum(coar_cells) kappa_j.
 *
 * Every cell in the neighborhood of cell i gets a weight 1/totalVolume. Note that proper division by the grid
 * resolution is not made here; the user will have to ensure proper scaling of his/her variables when calling the actual
 * redistribution functions. The scaling factors depend on what is actually being redistributed, and the user will need
 * to work this out on paper.
 *
 * The code has only been verified and validated for a redistribution radius of 1, which is what chombo-discharge uses.
 * Larger radii are accepted but untested; with radius 2, mass is known to be lost across a refinement ratio of 4.
 */
class EBMassRedistribution
{
public:
  /**
   * @brief Weak constructor. Need to call define afterwards
   */
  EBMassRedistribution() noexcept;

  /**
   * @brief Copy constructor is not allowed.
   */
  EBMassRedistribution(const EBMassRedistribution& a_other) = delete;

  /**
   * @brief Full constructor. Calls the define function and puts object in usable state.
   * @details If there is a finer level, a_eblgFine and a_eblgRefined must be defined. If there is a coarser grid level
   * then a_eblgCoar and a_eblgCoarsened must be defined.
   * @param[in] a_eblgCoar             Coarser grid level
   * @param[in] a_eblgCoarsened        Coarsened grid
   * @param[in] a_eblg                 Grids on this level
   * @param[in] a_eblgFine             Fine grid
   * @param[in] a_refToCoar            Refinement factor between this level and the coarse level
   * @param[in] a_refToFine            Refinement factor between this level and the fine level
   * @param[in] a_redistRadius        Radius of the redistribution neighbourhood, in cells. Only verified and validated
   * for 1.
   * @param[in] a_dx                   Grid spacing of this level in each direction, which with a_probLo places
   * cells in r.
   * @param[in] a_probLo               Lower corner of the domain.
   * @param[in] a_eblgRefined        Refined grids, with geometry copied from the fine level (see
   * PhaseRealm::defineEBLevelGridFiCo). Their ghost cells must reach a_refToFine * a_redistRadius cells.
   * @param[in] a_fineCellsRefined    Cells of a_eblgRefined that hold the fine level's geometry, for assertions
   * (null without a fine level and in release builds).
   */
  EBMassRedistribution(const EBLevelGrid&                             a_eblgCoar,
                       const EBLevelGrid&                             a_eblgCoarsened,
                       const EBLevelGrid&                             a_eblg,
                       const EBLevelGrid&                             a_eblgRefined,
                       const RefCountedPtr<LevelData<BaseFab<bool>>>& a_fineCellsRefined,
                       const EBLevelGrid&                             a_eblgFine,
                       const int                                      a_refToCoar,
                       const int                                      a_refToFine,
                       const int                                      a_redistRadius,
                       const RealVect&                                a_dx,
                       const RealVect&                                a_probLo) noexcept;

  /**
   * @brief Destructor (does nothing)
   */
  virtual ~EBMassRedistribution() noexcept;

  /**
   * @brief Define function. Puts object in usable state.
   * @details If there is a finer level, a_eblgFine and a_eblgRefined must be defined. If there is a coarser grid level
   * then a_eblgCoar and a_eblgCoarsened must be defined.
   * @param[in] a_eblgCoar             Coarser grid level
   * @param[in] a_eblgCoarsened        Coarsened grids
   * @param[in] a_eblg                 Grids on this level
   * @param[in] a_eblgRefined          Refined grids, with geometry copied from the fine level (see
   * PhaseRealm::defineEBLevelGridFiCo). Their ghost cells must reach a_refToFine * a_redistRadius cells.
   * @param[in] a_fineCellsRefined     Cells of a_eblgRefined that hold the fine level's geometry, for assertions
   * (null without a fine level and in release builds).
   * @param[in] a_eblgFine             Fine grid
   * @param[in] a_refToCoar            Refinement factor between this level and the coarse level
   * @param[in] a_refToFine            Refinement factor between this level and the fine level
   * @param[in] a_redistRadius        Radius of the redistribution neighbourhood, in cells. Only verified and validated
   * for 1.
   * @param[in] a_dx                   Grid spacing of this level in each direction, which with a_probLo places
   * cells in r.
   * @param[in] a_probLo               Lower corner of the domain.
   */
  virtual void
  define(const EBLevelGrid&                             a_eblgCoar,
         const EBLevelGrid&                             a_eblgCoarsened,
         const EBLevelGrid&                             a_eblg,
         const EBLevelGrid&                             a_eblgRefined,
         const RefCountedPtr<LevelData<BaseFab<bool>>>& a_fineCellsRefined,
         const EBLevelGrid&                             a_eblgFine,
         const int                                      a_refToCoar,
         const int                                      a_refToFine,
         const int                                      a_redistRadius,
         const RealVect&                                a_dx,
         const RealVect&                                a_probLo) noexcept;

  /**
   * @brief Redistribute the input quantity to the coarse level.
   * @details Uses a buffer of the operator, so it must not be called concurrently on the same operator.
   * @param[in,out] a_phiCoar   Data on coarse level
   * @param[in]    a_deltaM    Redistribution data on this level
   * @param[in]    a_scaleCoar Scaling factor for redistribution into the coarse level
   * @param[in]    a_variables Variables to redistribute
   */
  virtual void
  redistributeCoar(LevelData<EBCellFAB>&             a_phiCoar,
                   const LevelData<BaseIVFAB<Real>>& a_deltaM,
                   const Real&                       a_scaleCoar,
                   const Interval&                   a_variables) const noexcept;

  /**
   * @brief Redistribute the input quantity to this level.
   * @details Uses a buffer of the operator, so it must not be called concurrently on the same operator.
   * @param[in,out] a_phi       Data on this level
   * @param[in]    a_deltaM    Redistribution data on this level
   * @param[in]    a_scale     Scaling factor for redistribution on this level
   * @param[in]    a_variables Variables to redistribute
   */
  virtual void
  redistributeLevel(LevelData<EBCellFAB>&             a_phi,
                    const LevelData<BaseIVFAB<Real>>& a_deltaM,
                    const Real&                       a_scale,
                    const Interval&                   a_variables) const noexcept;

  /**
   * @brief Redistribute the input quantity to the fine level.
   * @details Uses a buffer of the operator, so it must not be called concurrently on the same operator.
   * @param[in]    a_deltaM    Redistribution data on this level
   * @param[in]    a_scaleFine Scaling factor for redistribution into the fine level
   * @param[in]    a_variables Variables to redistribute
   * @param[in] a_phiFine Phi fine
   */
  virtual void
  redistributeFine(LevelData<EBCellFAB>&             a_phiFine,
                   const LevelData<BaseIVFAB<Real>>& a_deltaM,
                   const Real&                       a_scaleFine,
                   const Interval&                   a_variables) const noexcept;

protected:
  /**
   * @brief Is defined or not
   */
  bool m_isDefined;

  /**
   * @brief Has coarse level or not
   */
  bool m_hasCoar;

  /**
   * @brief Has fine level or not
   */
  bool m_hasFine;

  /**
   * @brief Refinement factor between this level and the coarse level
   */
  int m_refToCoar;

  /**
   * @brief Refinement factor between this level and the fine level
   */
  int m_refToFine;

  /**
   * @brief Radius of the redistribution neighbourhood, in cells.
   */
  int m_redistRadius;

  /**
   * @brief Grid spacing of this level in each direction.
   * @details With m_probLo, it places cells in r. The redistribution is volume weighted, and in an axisymmetric build
   * a cell's volume carries its radius. See Measure.
   */
  RealVect m_dx;

  /**
   * @brief Lower corner of the domain.
   */
  RealVect m_probLo;

  /**
   * @brief Grids on coarser level
   */
  EBLevelGrid m_eblgCoar;

  /**
   * @brief Grids on this level that are a refinement of the coarser level
   */
  EBLevelGrid m_eblgCoarsened;

  /**
   * @brief Grids on this level
   */
  EBLevelGrid m_eblg;

  /**
   * @brief Grids on this level refined to the fine level's resolution, with the fine level's geometry copied on.
   */
  EBLevelGrid m_eblgRefined;

  /**
   * @brief Cells of m_eblgRefined that hold the fine level's geometry.
   */
  RefCountedPtr<LevelData<BaseFab<bool>>> m_fineCellsRefined;

  /**
   * @brief Fine grids
   */
  EBLevelGrid m_eblgFine;

  /**
   * @brief Copier for copying from the coarsening of this level to the coarse level.
   */
  Copier m_coarCopier;

  /**
   * @brief Copier for adding data from this level to this level (yes, really).
   */
  Copier m_levelCopier;

  /**
   * @brief Copier for copying from the refinement of this level to the fine level.
   */
  Copier m_fineCopier;

  /**
   * @brief Stencils for redistribution into valid grid cells on the coarse level.
   * @note Defined on this level (m_eblg), but the stencils contain VoFs on the coarse level
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_redistStencilsCoar;

  /**
   * @brief Stencils for redistribution into valid grid cells on this level.
   * @note Defined on this level (m_eblg), and the stencils contain VoFs on this level also.
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_redistStencilsLevel;

  /**
   * @brief Stencils for redistribution into valid grid cells on the fine level.
   * @note Defined on this level (m_eblg), but the stencils contain VoFs on the fine level
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_redistStencilsFine;

  /**
   * @brief Iterator for going through all cells on this level that we redistribute from
   */
  mutable LayoutData<VoFIterator> m_vofit;

  /**
   * @brief Buffer for the mass redistributed to the coarser level, on the coarsening of the grids of this level, with
   * the redistribution radius as ghost cells. Zeroed and filled by every call to redistributeCoar.
   */
  mutable LevelData<EBCellFAB> m_coarBuffer;

  /**
   * @brief Buffer for the mass redistributed on this level, with the redistribution radius as ghost cells. Zeroed and
   * filled by every call to redistributeLevel.
   */
  mutable LevelData<EBCellFAB> m_levelBuffer;

  /**
   * @brief Buffer for the mass redistributed to the finer level, on the refinement of the grids of this level, with the
   * refinement ratio times the redistribution radius as ghost cells. Zeroed and filled by every call to
   * redistributeFine.
   */
  mutable LevelData<EBCellFAB> m_fineBuffer;

  /**
   * @brief Define redistribution stencils
   */
  virtual void
  defineStencils() noexcept;

  /**
   * @brief Define the copiers and the buffers of the coarse, level and fine redistribution.
   */
  virtual void
  defineBuffers() noexcept;

  /**
   * @brief Define the valid region of this level.
   * @param[in,out] a_validCells Valid grid cells on this level.
   */
  virtual void
  defineValidCells(LevelData<BaseFab<bool>>& a_validCells) const noexcept;

  /**
   * @brief Define the cells on the coarse side of the CF interface that we would redistribute to.
   * @param[in] a_interfaceCells Interface cells
   */
  virtual void
  defineInterfaceCells(LevelData<BaseFab<bool>>& a_interfaceCells) const noexcept;
};

#include <CD_NamespaceFooter.H>

#endif
