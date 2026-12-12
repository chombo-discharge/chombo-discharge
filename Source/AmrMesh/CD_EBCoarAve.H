/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBCoarAve.H
 * @brief  Declaration of conservative coarsening utility
 * @author Robert Marskar
 */

#ifndef CD_EBCOARAVE_H
#define CD_EBCOARAVE_H

// Std includes
#include <utility>
#include <vector>

// Chombo includes
#include <AggStencil.H>
#include <EBLevelGrid.H>
#include <VoFIterator.H>
#include <FaceIterator.H>
#include <BaseIVFAB.H>
#include <LayoutData.H>
#include <LevelData.H>
#include <EBCellFAB.H>
#include <EBFluxFAB.H>

// Our includes
#include <CD_Average.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Class which replaces data at coarse level of refinement with average
 * at fine level of refinement.
 * @details When defining this class, use the EBLevelGrid-based constructors if the coarsened grids are available.
 */
class EBCoarAve
{
public:
  /**
   * @brief Type of coarsening supported
   */
  enum class Type
  {
    Arithmetic,
    Conservative,
    Harmonic
  };

  /**
   * @brief Default constructor. Must call define afterwards.
   */
  EBCoarAve() noexcept;

  /**
   * @brief Copy constructor not allowed
   */
  EBCoarAve(const EBCoarAve& a_other) = delete;

  /**
   * @brief Defining constructor. Calls the define function.
   * @param[in] a_eblgFine  Fine grids
   * @param[in] a_eblgCoar  Coarse grids
   * @param[in] a_eblgCoFi  Coarsened fine grids
   * @param[in] a_finerVoFs Finer VoFs of the irregular VoFs of the coarsened fine grids, on their grids.
   * @param[in] a_refRat    Refinement ratio between coarse and level
   * @param[in] a_dxCoar    Grid spacing of the coarse level in each direction, which with a_probLo places cells in r.
   * @param[in] a_probLo    Lower corner of the domain.
   */
  EBCoarAve(const EBLevelGrid&                             a_eblgFine,
            const EBLevelGrid&                             a_eblgCoar,
            const EBLevelGrid&                             a_eblgCoFi,
            const LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs,
            const int&                                     a_refRat,
            const RealVect&                                a_dxCoar,
            const RealVect&                                a_probLo) noexcept;

  /**
   * @brief Destructor (does nothing)
   */
  virtual ~EBCoarAve() noexcept;

  /**
   * @brief Define function -- puts operator in usable state.
   * @param[in] a_eblgFine  Fine grids
   * @param[in] a_eblgCoar  Coarse grids
   * @param[in] a_eblgCoFi  Coarsened fine grids
   * @param[in] a_finerVoFs Finer VoFs of the irregular VoFs of the coarsened fine grids, on their grids.
   * @param[in] a_refRat    Refinement ratio between coarse and level
   * @param[in] a_dxCoar    Grid spacing of the coarse level in each direction, which with a_probLo places cells in r.
   * @param[in] a_probLo    Lower corner of the domain.
   */
  virtual void
  define(const EBLevelGrid&                             a_eblgFine,
         const EBLevelGrid&                             a_eblgCoar,
         const EBLevelGrid&                             a_eblgCoFi,
         const LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs,
         const int&                                     a_refRat,
         const RealVect&                                a_dxCoar,
         const RealVect&                                a_probLo) noexcept;

  /**
   * @brief Assignment not allowed.
   */
  virtual void
  operator=(const EBCoarAve& fabin) = delete;

  /**
   * @brief Do an average of cell data.
   * @param[in,out] a_coarData  Coarse data
   * @param[in]    a_fineData  Fine data
   * @param[in]    a_variables Variables to coarsen
   * @param[in]    a_average   Averaging method
   */
  virtual void
  averageData(LevelData<EBCellFAB>&       a_coarData,
              const LevelData<EBCellFAB>& a_fineData,
              const Interval&             a_variables,
              const Average&              a_average) const noexcept;

  /**
   * @brief Do an average of face data.
   * @param[in,out] a_coarData  Coarse data
   * @param[in]    a_fineData  Fine data
   * @param[in]    a_variables Variables to coarsen
   * @param[in]    a_average   Averaging method
   */
  virtual void
  averageData(LevelData<EBFluxFAB>&       a_coarData,
              const LevelData<EBFluxFAB>& a_fineData,
              const Interval&             a_variables,
              const Average&              a_average) const noexcept;

  /**
   * @brief Do an average of EB data.
   * @param[in,out] a_coarData  Coarse data
   * @param[in]    a_fineData  Fine data
   * @param[in]    a_variables Variables to coarsen
   * @param[in]    a_average   Averaging method
   */
  virtual void
  averageData(LevelData<BaseIVFAB<Real>>&       a_coarData,
              const LevelData<BaseIVFAB<Real>>& a_fineData,
              const Interval&                   a_variables,
              const Average&                    a_average) const noexcept;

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
   * @details With m_probLo, it places cells in r; conservative averages weight finer cells by their radii in an
   * axisymmetric build. See Measure::radiusRatio.
   */
  RealVect m_dxCoar;

  /**
   * @brief Lower corner of the domain.
   */
  RealVect m_probLo;

  /**
   * @brief Fine grids
   */
  EBLevelGrid m_eblgFine;

  /**
   * @brief Coarse grids
   */
  EBLevelGrid m_eblgCoar;

  /**
   * @brief Coarsened fine grids
   */
  EBLevelGrid m_eblgCoFi;

  /**
   * @brief Copiers from m_eblgCoFi to m_eblgCoar, one per ghost vector of the coarse data.
   * @details Looked up by exact ghost vector. IntVect::operator< is not a strict weak ordering, so it cannot key an
   * ordered container.
   */
  mutable std::vector<std::pair<IntVect, Copier>> m_cellCopiers;

  /**
   * @brief Copiers from m_eblgCoFi to m_eblgCoar, one per ghost vector of the coarse data.
   * @details Looked up by exact ghost vector. IntVect::operator< is not a strict weak ordering, so it cannot key an
   * ordered container.
   */
  mutable std::vector<std::pair<IntVect, Copier>> m_faceCopiers;

  /**
   * @brief Copiers from m_eblgCoFi to m_eblgCoar, one per ghost vector of the coarse data.
   * @details Looked up by exact ghost vector. IntVect::operator< is not a strict weak ordering, so it cannot key an
   * ordered container.
   */
  mutable std::vector<std::pair<IntVect, Copier>> m_ebCopiers;

  /**
   * @brief Cell-centered buffer on the coarsened fine layout, one component and no ghost cells.
   * @details Each variable is averaged into this buffer and then copied to the coarse data.
   */
  mutable LevelData<EBCellFAB> m_cellBuffer;

  /**
   * @brief Face-centered buffer on the coarsened fine layout, one component and no ghost cells.
   * @details Each variable is averaged into this buffer and then copied to the coarse data.
   */
  mutable LevelData<EBFluxFAB> m_faceBuffer;

  /**
   * @brief EB buffer on the irregular cells of the coarsened fine layout, one component and no ghost
   * cells.
   * @details Each variable is averaged into this buffer and then copied to the coarse data.
   */
  mutable LevelData<BaseIVFAB<Real>> m_ebBuffer;

  /**
   * @brief Irregular cells on the coarsened fine layout
   */
  LayoutData<IntVectSet> m_irregSetsCoFi;

  /**
   * @brief Irregular cells on the coarsened fine layout
   */
  mutable LayoutData<VoFIterator> m_irregCellsCoFi;

  /**
   * @brief Irregular faces on the coarsened fine layout
   */
  mutable LayoutData<std::map<int, FaceIterator>> m_irregFacesCoFi;

  /**
   * @brief Stencils for arithmetic coarsening of volume data
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_cellArithmeticStencils;

  /**
   * @brief Stencils for harmonic coarsening of volume data
   * @note This is different than the cellConservative and cellArithmetic stencils because its weights are all one and
   * the harmonic average is applied differently.
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_cellHarmonicStencils;

  /**
   * @brief Stencils for conservative coarsening of volume data
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_cellConservativeStencils;

  /**
   * @brief Stencils for arithmetic coarsening of face data
   */
  LayoutData<std::map<int, BaseIFFAB<FaceStencil>>> m_faceArithmeticStencils;

  /**
   * @brief Stencils for harmonic coarsening of face data
   */
  LayoutData<std::map<int, BaseIFFAB<FaceStencil>>> m_faceHarmonicStencils;

  /**
   * @brief Stencils for conservative coarsening of face data
   */
  LayoutData<std::map<int, BaseIFFAB<FaceStencil>>> m_faceConservativeStencils;

  /**
   * @brief Stencils for arithmetic coarsening of EB data
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_ebArithmeticStencils;

  /**
   * @brief Stencils for harmonic coarsening of EB data
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_ebHarmonicStencils;

  /**
   * @brief Stencils for conservative coarsening of EB data
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_ebConservativeStencils;

  /**
   * @brief Define stencils for the various coarsening functions of cell data
   * @param[in] a_finerVoFs Finer VoFs of the irregular VoFs of the coarsened fine grids.
   */
  virtual void
  defineCellStencils(const LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs) noexcept;

  /**
   * @brief Define stencils for the various coarsening functions of face data
   * @param[in] a_finerVoFs Finer VoFs of the irregular VoFs of the coarsened fine grids.
   */
  virtual void
  defineFaceStencils(const LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs) noexcept;

  /**
   * @brief Define stencils for the various coarsening functions of EB data
   * @param[in] a_finerVoFs Finer VoFs of the irregular VoFs of the coarsened fine grids.
   */
  virtual void
  defineEBStencils(const LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs) noexcept;

  /**
   * @brief Define buffer storage
   * @details Allocates the one-component cell, face and EB buffers on the coarsened fine layout.
   */
  virtual void
  defineBuffers() noexcept;

  /**
   * @brief Do an arithmetic average of cell-centered data when coarsening.
   * @param[in,out] a_coarData Coarse data
   * @param[in]    a_fineData Fine data
   * @param[in]    a_datInd Grid index
   * @param[in]    a_coarVar Coarse variables
   * @param[in]    a_fineVar Fine variable
   */
  virtual void
  arithmeticAverage(EBCellFAB&       a_coarData,
                    const EBCellFAB& a_fineData,
                    const DataIndex& a_datInd,
                    const int&       a_coarVar,
                    const int&       a_fineVar) const noexcept;
  /**
   * @brief Do a harmonic average of cell-centered data when coarsening.
   * @param[in,out] a_coarData Coarse data
   * @param[in]    a_fineData Fine data
   * @param[in]    a_datInd Grid index
   * @param[in]    a_coarVar Coarse variables
   * @param[in]    a_fineVar Fine variable
   */
  virtual void
  harmonicAverage(EBCellFAB&       a_coarData,
                  const EBCellFAB& a_fineData,
                  const DataIndex& a_datInd,
                  const int&       a_coarVar,
                  const int&       a_fineVar) const noexcept;

  /**
   * @brief Do a conservative average of cell-centered data when coarsening.
   * @param[in,out] a_coarData Coarse data
   * @param[in]    a_fineData Fine data
   * @param[in]    a_datInd Grid index
   * @param[in]    a_coarVar Coarse variables
   * @param[in]    a_fineVar Fine variable
   */
  virtual void
  conservativeAverage(EBCellFAB&       a_coarData,
                      const EBCellFAB& a_fineData,
                      const DataIndex& a_datInd,
                      const int&       a_coarVar,
                      const int&       a_fineVar) const noexcept;

  /**
   * @brief Do an arithmetic average of face-centered data when coarsening.
   * @param[in,out] a_coarData Coarse data
   * @param[in]    a_fineData Fine data
   * @param[in]    a_datInd Grid index
   * @param[in]    a_coarVar Coarse variable
   * @param[in]    a_fineVar Fine variable
   * @param[in]    a_dir Face direction
   */
  virtual void
  arithmeticAverage(EBFaceFAB&       a_coarData,
                    const EBFaceFAB& a_fineData,
                    const DataIndex& a_datInd,
                    const int&       a_coarVar,
                    const int&       a_fineVar,
                    const int&       a_dir) const noexcept;

  /**
   * @brief Do a harmonic average of face-centered data when coarsening.
   * @param[in,out] a_coarData Coarse data
   * @param[in]    a_fineData Fine data
   * @param[in]    a_datInd Grid index
   * @param[in]    a_coarVar Coarse variable
   * @param[in]    a_fineVar Fine variable
   * @param[in]    a_dir Face direction
   */
  virtual void
  harmonicAverage(EBFaceFAB&       a_coarData,
                  const EBFaceFAB& a_fineData,
                  const DataIndex& a_datInd,
                  const int&       a_coarVar,
                  const int&       a_fineVar,
                  const int&       a_dir) const noexcept;

  /**
   * @brief Do a conservative average of face-centered data when coarsening.
   * @param[in,out] a_coarData Coarse data
   * @param[in]    a_fineData Fine data
   * @param[in]    a_datInd Grid index
   * @param[in]    a_coarVar Coarse variable
   * @param[in]    a_fineVar Fine variable
   * @param[in]    a_dir Face direction
   */
  virtual void
  conservativeAverage(EBFaceFAB&       a_coarData,
                      const EBFaceFAB& a_fineData,
                      const DataIndex& a_datInd,
                      const int&       a_coarVar,
                      const int&       a_fineVar,
                      const int&       a_dir) const noexcept;

  /**
   * @brief Arithmetic average data defined on irregular cells
   * @param[in,out] a_coarData Coarse data
   * @param[in]    a_fineData Fine data
   * @param[in]    a_datInd Grid index
   * @param[in]    a_coarVar Coarse variable
   * @param[in] a_fineVar Fine var
   */
  virtual void
  arithmeticAverage(BaseIVFAB<Real>&       a_coarData,
                    const BaseIVFAB<Real>& a_fineData,
                    const DataIndex&       a_datInd,
                    const int&             a_coarVar,
                    const int&             a_fineVar) const noexcept;

  /**
   * @brief Harmonic average data defined on irregular cells
   * @param[in,out] a_coarData Coarse data
   * @param[in]    a_fineData Fine data
   * @param[in]    a_datInd Grid index
   * @param[in]    a_coarVar Coarse variable
   * @param[in] a_fineVar Fine var
   */
  virtual void
  harmonicAverage(BaseIVFAB<Real>&       a_coarData,
                  const BaseIVFAB<Real>& a_fineData,
                  const DataIndex&       a_datInd,
                  const int&             a_coarVar,
                  const int&             a_fineVar) const noexcept;

  /**
   * @brief Conservatively average data defined on irregular cells
   * @param[in,out] a_coarData Coarse data
   * @param[in]    a_fineData Fine data
   * @param[in]    a_datInd Grid index
   * @param[in]    a_coarVar Coarse variable
   * @param[in] a_fineVar Fine var
   */
  virtual void
  conservativeAverage(BaseIVFAB<Real>&       a_coarData,
                      const BaseIVFAB<Real>& a_fineData,
                      const DataIndex&       a_datInd,
                      const int&             a_coarVar,
                      const int&             a_fineVar) const noexcept;
};

#include <CD_NamespaceFooter.H>

#endif
