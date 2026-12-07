/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBMGRestrict.H
 * @brief  Declaration of a restriction operator for EB geometric multigrid
 * @author Robert Marskar
 */

#ifndef CD_EBMGRESTRICT_H
#define CD_EBMGRESTRICT_H

// Chombo includes
#include <EBLevelGrid.H>
#include <ProblemDomain.H>
#include <LevelData.H>
#include <EBCellFAB.H>
#include <BaseIVFAB.H>
#include <LayoutData.H>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Class for restricting multigrid residual onto a coarser grid.
 * @details This class defines an operator for setting phiC = 1/Nref^D * sum(phiFine). This assumes that the input data
 * has already been scaled by the volume fraction (which is what the EB multigrid operators do anyways).
 */
class EBMGRestrict
{
public:
  /**
   * @brief Default constructor. User must subsequently call the define function
   */
  EBMGRestrict() noexcept;

  /**
   * @brief Full constructor. Calls the define function
   * @param[in] a_eblgFine Fine level
   * @param[in] a_eblgCoFi  Fine level coarsened by a_refRat.
   * @param[in] a_eblgCoar  Coarse level
   * @param[in] a_finerVoFs Finer VoFs of the irregular VoFs of a_eblgCoFi, on a_eblgCoFi's grids.
   * @param[in] a_refRat    Refinement factor between levels.
   * @param[in] a_dxCoar    Grid spacing of the coarse level in each direction, which with a_probLo places cells in r.
   * @param[in] a_probLo    Lower corner of the domain.
   */
  EBMGRestrict(const EBLevelGrid&                             a_eblgFine,
               const EBLevelGrid&                             a_eblgCoFi,
               const EBLevelGrid&                             a_eblgCoar,
               const LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs,
               const int&                                     a_refRat,
               const RealVect&                                a_dxCoar,
               const RealVect&                                a_probLo) noexcept;

  /**
   * @brief Destructor
   */
  virtual ~EBMGRestrict() noexcept;

  /**
   * @brief Define function.
   * @param[in] a_eblgFine Fine level
   * @param[in] a_eblgCoFi  Fine level coarsened by a_refRat.
   * @param[in] a_eblgCoar  Coarse level
   * @param[in] a_finerVoFs Finer VoFs of the irregular VoFs of a_eblgCoFi, on a_eblgCoFi's grids.
   * @param[in] a_refRat    Refinement factor between levels.
   * @param[in] a_dxCoar    Grid spacing of the coarse level in each direction, which with a_probLo places cells in r.
   * @param[in] a_probLo    Lower corner of the domain.
   */
  virtual void
  define(const EBLevelGrid&                             a_eblgFine,
         const EBLevelGrid&                             a_eblgCoFi,
         const EBLevelGrid&                             a_eblgCoar,
         const LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs,
         const int&                                     a_refRat,
         const RealVect&                                a_dxCoar,
         const RealVect&                                a_probLo) noexcept;

  /**
   * @brief Restrict residual onto the coarse grid.
   * @details This replaces the coarse-grid residual by an average of the fine-grid residual. Only affects the invalid
   * region of the coarse grid.
   * @param[in,out] a_coarData  Coarse-grid residual.
   * @param[in]    a_fineData  Fine-grid residual
   * @param[in]    a_variables Variables to restrict
   */
  virtual void
  restrictResidual(LevelData<EBCellFAB>&       a_coarData,
                   const LevelData<EBCellFAB>& a_fineData,
                   const Interval              a_variables) const noexcept;

protected:
  /**
   * @brief Defined or not
   */
  bool m_isDefined;

  /**
   * @brief Refinement ratio
   */
  int m_refRat;

  /**
   * @brief Grid spacing of the coarse level in each direction.
   * @details With m_probLo, it places cells in r: the restriction is volume weighted, and in an axisymmetric build a
   * finer cell is weighted by its radius. See Measure::radiusRatio.
   */
  RealVect m_dxCoar;

  /**
   * @brief Lower corner of the domain.
   */
  RealVect m_probLo;

  /**
   * @brief Number of ghost cells in data holders
   */
  IntVect m_ghostPhi;

  /**
   * @brief Fine grid
   */
  EBLevelGrid m_eblgFine;

  /**
   * @brief Coarse grid
   */
  EBLevelGrid m_eblgCoar;

  /**
   * @brief Coarsened fine grids
   */
  EBLevelGrid m_eblgCoFi;

  /**
   * @brief Copier for making copying from the coarsened fine grids to the coarse grid go faster.
   */
  Copier m_copier;

  /**
   * @brief Buffer on the coarsened fine grids, for one variable at a time.
   */
  mutable LevelData<EBCellFAB> m_coFiData;

  /**
   * @brief Iterator for iterating over cut-cells on the coarse level
   */
  mutable LayoutData<VoFIterator> m_vofitCoar;

  /**
   * @brief Restriction stencils near the EB.
   * @details The stencils are defined on the coarse-grid, but reach into the fine grid.
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_restrictStencils;
};

#include <CD_NamespaceFooter.H>

#endif
