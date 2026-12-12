/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBCoarseToFineInterp.H
 * @brief  Declaration of an aggregated class for regrid operations.
 * @author Robert Marskar
 */

#ifndef CD_EBCOARSETOFINEINTERP_H
#define CD_EBCOARSETOFINEINTERP_H

// Std includes
#include <utility>
#include <vector>

// Chombo includes
#include <EBLevelGrid.H>
#include <LevelData.H>
#include <EBCellFAB.H>
#include <BaseIVFAB.H>
#include <LayoutData.H>
#include <RefCountedPtr.H>

// Our includes
#include <CD_NamespaceHeader.H>

/**
 * @brief Class for interpolating data to fine grids. Can use constant interpolation or include limiters.
 * @details This class should be used through the interpolate methods. The methods will switch between various supported
 * interpolation methods for the data types.
 * For EBCellFAB-type data we support PWC, ConservativePWC, ConservativeMinMod, ConservativeMonotonizedCentral,
 * ConservativeSuperbee For BASEIVFAB-type data we support PWC and ConservativePWC
 */
class EBCoarseToFineInterp
{
public:
  /**
   * @brief Type of interpolation methods supported.
   * PWC = Piecewise constant, ignoring the embedded boundary. This is not conservative.
   * ConservativePWC = Piecewise constant, including the EB volume/area fractions boundary.
   * ConservativeMinMod = Min-mod slope for interpolation.
   * ConservativeMonotonizedCentral = Monotonized central slope for interpolation.
   */
  enum Type
  {
    PWC,
    ConservativePWC,
    ConservativeMinMod,
    ConservativeMonotonizedCentral,
    ConservativeSuperbee,
  };

  /**
   * @brief Default constructor. Must subsequently call the define method.
   */
  EBCoarseToFineInterp() noexcept;

  /**
   * @brief Constructor. Constructs a valid object which can be used for regridding.
   * @param[in] a_eblgFine  The fine grid.
   * @param[in] a_eblgCoFi  Coarsened fine grid.
   * @param[in] a_eblgCoar  The coarse grid.
   * @param[in] a_finerVoFs Finer VoFs of the irregular VoFs of the coarsened fine grid, on its grids.
   * @param[in] a_refRat    Refinement ratio between fine and coarse.
   * @param[in] a_dxCoar    Grid spacing of the coarse level in each direction, which with a_probLo places cells in r.
   * @param[in] a_probLo    Lower corner of the domain.
   */
  EBCoarseToFineInterp(const EBLevelGrid&                                            a_eblgFine,
                       const EBLevelGrid&                                            a_eblgCoFi,
                       const EBLevelGrid&                                            a_eblgCoar,
                       const RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>& a_finerVoFs,
                       const int&                                                    a_refRat,
                       const RealVect&                                               a_dxCoar,
                       const RealVect&                                               a_probLo) noexcept;

  /**
   * @brief Disallowed copy constructor
   */
  EBCoarseToFineInterp(const EBCoarseToFineInterp&) = delete;

  /**
   * @brief Disallowed move constructor
   */
  EBCoarseToFineInterp(const EBCoarseToFineInterp&&) = delete;

  /**
   * @brief Destructor
   */
  virtual ~EBCoarseToFineInterp() noexcept;

  /**
   * @brief Disallowed copy operator
   */
  EBCoarseToFineInterp&
  operator=(const EBCoarseToFineInterp&) = delete;

  /**
   * @brief Disallowed move operator
   */
  EBCoarseToFineInterp&
  operator=(const EBCoarseToFineInterp&&) = delete;

  /**
   * @brief Define operation. Puts object in usable state.
   * @param[in] a_eblgFine  The fine grid.
   * @param[in] a_eblgCoFi  Coarsened fine grid.
   * @param[in] a_eblgCoar  The coarse grid.
   * @param[in] a_finerVoFs Finer VoFs of the irregular VoFs of the coarsened fine grid, on its grids.
   * @param[in] a_refRat    Refinement ratio between fine and coarse.
   * @param[in] a_dxCoar    Grid spacing of the coarse level in each direction, which with a_probLo places cells in r.
   * @param[in] a_probLo    Lower corner of the domain.
   */
  virtual void
  define(const EBLevelGrid&                                            a_eblgFine,
         const EBLevelGrid&                                            a_eblgCoFi,
         const EBLevelGrid&                                            a_eblgCoar,
         const RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>& a_finerVoFs,
         const int&                                                    a_refRat,
         const RealVect&                                               a_dxCoar,
         const RealVect&                                               a_probLo) noexcept;

  /**
   * @brief Interpolate to the fine grid using the specified method.
   * @param[out] a_fineData  Fine-grid data.
   * @param[in]  a_coarData  Coarse data
   * @param[in]  a_variables Variables to interpolate to the fine grid.
   * @param[in]  a_interpType Interpolation type
   */
  virtual void
  interpolate(LevelData<EBCellFAB>&             a_fineData,
              const LevelData<EBCellFAB>&       a_coarData,
              const Interval&                   a_variables,
              const EBCoarseToFineInterp::Type& a_interpType) const noexcept;

  /**
   * @brief Interpolate to the fine grid using the specified method.
   * @param[out] a_fineData  Fine-grid data
   * @param[in]  a_coarData  Coarse data
   * @param[in]  a_variables Variables to interpolate to the fine grid.
   * @param[in]  a_interpType Interpolation type
   */
  virtual void
  interpolate(LevelData<BaseIVFAB<Real>>&       a_fineData,
              const LevelData<BaseIVFAB<Real>>& a_coarData,
              const Interval&                   a_variables,
              const EBCoarseToFineInterp::Type& a_interpType) const noexcept;

protected:
  /**
   * @brief Supported slope limiters for conservative interpolation with slopes.
   */
  enum class SlopeLimiter
  {
    MinMod,
    MonotonizedCentral,
    Superbee
  };

  /**
   * @brief Is defined or not
   */
  bool m_isDefined;

  /**
   * @brief Refinement factor
   */
  int m_refRat;

  /**
   * @brief Grid spacing of the coarse level in each direction.
   * @details With m_probLo, it places cells in r: in an axisymmetric build the conservative interpolations weight the
   * finer cells by their radii. See Measure::radiusRatio.
   */
  RealVect m_dxCoar;

  /**
   * @brief Lower corner of the domain.
   */
  RealVect m_probLo;

  /**
   * @brief Copier for making copying from m_eblg to m_eblgCoFi go faster
   */
  mutable Copier m_ebCopier;

  /**
   * @brief Copiers from the coarse data to the coarsened fine data, one per ghost vector of the coarse data.
   * @details Looked up by exact ghost vector. IntVect::operator< is not a strict weak ordering, so it cannot key an
   * ordered container.
   */
  mutable std::vector<std::pair<IntVect, Copier>> m_cellCopiers;

  /**
   * @brief Fine grid.
   */
  EBLevelGrid m_eblgFine;

  /**
   * @brief Coarse grid
   */
  EBLevelGrid m_eblgCoar;

  /**
   * @brief Coarsened fine grid (i.e., has same ProblemDomain as m_eblgCoar);
   */
  EBLevelGrid m_eblgCoFi;

  /**
   * @brief Finer VoFs of the irregular VoFs of the coarsened fine grid.
   */
  RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>> m_finerVoFs;

  /**
   * @brief Weights in cut-cells when regridding conservatively
   * @details Defined over the fine layout.
   */
  LevelData<BaseIVFAB<Real>> m_volumeWeights;

  /**
   * @brief Weights in cut-cells when regridding conservatively
   * @details Defined over the fine layout.
   */
  LevelData<BaseIVFAB<Real>> m_areaWeights;

  /**
   * @brief Data holder for holding data on the coarsened fine grids.
   * @note I'm letting this live as a permanent buffer, simply because its memory footprint is so small.
   */
  mutable LevelData<BaseIVFAB<Real>> m_irregCoFi;

  /**
   * @brief Iterator for valid cut-cells.
   * @details This iterator runs over the valid fine cells.
   */
  mutable LayoutData<VoFIterator> m_fineVoFs;

  /**
   * @brief Iterator for coarse grid cells.
   */
  mutable LayoutData<VoFIterator> m_coarVoFs;

  /**
   * @brief Define weights for cut-cell conservative regridding
   */
  virtual void
  defineWeights() noexcept;

  /**
   * @brief Piecewise constant interpolation of an EBCellFAB. This ignores the volume fraction. This sets
   * the fine-grid data to the coarse-grid data, so it is not conservative.
   * @param[out] a_fineData Fine-grid data.
   * @param[in]  a_coarData Coarse data
   * @param[in]  a_dit Grid index.
   * @param[in]  a_fineVar Fine-grid variable
   * @param[in]  a_coarVar Coarse-grid variable
   */
  virtual void
  interpolatePWC(EBCellFAB&       a_fineData,
                 const EBCellFAB& a_coarData,
                 const DataIndex& a_dit,
                 const int&       a_fineVar,
                 const int&       a_coarVar) const noexcept;

  /**
   * @brief Piecewise constant interpolation of an EBCellFAB. Does not use slopes
   * @param[out] a_fineData Piecewise constant interpolation of the coarse data.
   * @param[in]  a_coarData Coarse data
   * @param[in]  a_dit Grid index.
   * @param[in]  a_fineVar Fine-grid variable
   * @param[in]  a_coarVar Coarse-grid variable
   */
  virtual void
  interpolateConservativePWC(EBCellFAB&       a_fineData,
                             const EBCellFAB& a_coarData,
                             const DataIndex& a_dit,
                             const int&       a_fineVar,
                             const int&       a_coarVar) const noexcept;

  /**
   * @brief Sloped interpolation of an EBCellFAB. Uses specified input slope.
   * @param[out] a_fineData Piecewise constant interpolation of the coarse data.
   * @param[in]  a_coarData Coarse data
   * @param[in]  a_dit Grid index.
   * @param[in]  a_fineVar Fine-grid variable
   * @param[in]  a_coarVar Coarse-grid variable
   * @param[in]  a_limiter Which slope limiter to use.
   */
  virtual void
  interpolateConservativeSlope(EBCellFAB&          a_fineData,
                               const EBCellFAB&    a_coarData,
                               const DataIndex&    a_dit,
                               const int&          a_fineVar,
                               const int&          a_coarVar,
                               const SlopeLimiter& a_limiter) const noexcept;

  /**
   * @brief Piecewise constant interpolation of an EB-data. This ignores the area fraction. This sets
   * the fine-grid data to the coarse-grid data.
   * @param[out] a_fineData Fine-grid data.
   * @param[in]  a_coarData Coarse data
   * @param[in]  a_dit Grid index.
   * @param[in]  a_fineVar Fine-grid variable
   * @param[in]  a_coarVar Coarse-grid variable
   */
  virtual void
  interpolatePWC(BaseIVFAB<Real>&       a_fineData,
                 const BaseIVFAB<Real>& a_coarData,
                 const DataIndex&       a_dit,
                 const int&             a_fineVar,
                 const int&             a_coarVar) const noexcept;

  /**
   * @brief Piecewise constant interpolation of an EB-data. This includes the area fraction and is therefore
   * conservative.
   * @param[out] a_fineData Fine-grid data.
   * @param[in]  a_coarData Coarse data
   * @param[in]  a_dit Grid index.
   * @param[in]  a_fineVar Fine-grid variable
   * @param[in]  a_coarVar Coarse-grid variable
   */
  virtual void
  interpolateConservativePWC(BaseIVFAB<Real>&       a_fineData,
                             const BaseIVFAB<Real>& a_coarData,
                             const DataIndex&       a_dit,
                             const int&             a_fineVar,
                             const int&             a_coarVar) const noexcept;

  /**
   * @brief Check if the interpolation conserved. This will print an error message if it didn't.
   * @param[out] a_fineData Fine-grid data.
   * @param[in]  a_coarData Coarse data
   * @param[in]  a_dit Grid index.
   * @param[in]  a_fineVar Fine-grid variable
   * @param[in]  a_coarVar Coarse-grid variable
   */
  virtual void
  checkConservation(const EBCellFAB& a_fineData,
                    const EBCellFAB& a_coarData,
                    const DataIndex& a_dit,
                    const int        a_fineVar,
                    const int        a_coarVar) const noexcept;

  /**
   * @brief Check if the interpolation conserved. This will print an error message if it didn't.
   * @param[out] a_fineData Fine-grid data.
   * @param[in]  a_coarData Coarse data
   * @param[in]  a_dit Grid index.
   * @param[in]  a_fineVar Fine-grid variable
   * @param[in]  a_coarVar Coarse-grid variable
   */
  virtual void
  checkConservation(const BaseIVFAB<Real>& a_fineData,
                    const BaseIVFAB<Real>& a_coarData,
                    const DataIndex&       a_dit,
                    const int              a_fineVar,
                    const int              a_coarVar) const noexcept;
};

#include <CD_NamespaceFooter.H>

#endif
