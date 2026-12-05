/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBAMRSurfaceDeposition.H
 * @brief  Declaration of a class for handling surface deposition of particles with EB and AMR
 * @author Robert Marskar
 */

#ifndef CD_EBAMRSURFACEDEPOSITION_H
#define CD_EBAMRSURFACEDEPOSITION_H

// Chombo includes
#include <RefCountedPtr.H>
#include <Copier.H>
#include <EBLevelGrid.H>

// Our includes
#include <CD_EBAMRData.H>
#include <CD_ParticleContainer.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief class for handling surface deposition of particles with EB and AMR.
 */
class EBAMRSurfaceDeposition
{
public:
  /**
   * @brief Default constructor. Leaves the object in undefined state and requires the user to call the define function
   */
  EBAMRSurfaceDeposition() noexcept;

  /**
   * @brief Full constructor. Calls the define function.
   * @param[in] a_ebGrids              Grids
   * @param[in] a_ebGridsCoarsenedFine Coarsened fine grids. Entry lvl is level lvl+1 coarsened to level lvl.
   * @param[in] a_finerVoFs            Finer VoFs of the irregular VoFs of the coarsened fine grids, on their grids
   * (see PhaseRealm::getFinerVoFs).
   * @param[in] a_refRat               Refinement factory between levels
   * @param[in] a_dx                   Grid resolutions.
   * @param[in] a_probLo               Lower-left corner of physical domain.
   * @param[in] a_finestLevel          Finest grid level.
   * @param[in] a_radius               Deposition radius
   */
  EBAMRSurfaceDeposition(const Vector<RefCountedPtr<EBLevelGrid>>&                             a_ebGrids,
                         const Vector<RefCountedPtr<EBLevelGrid>>&                             a_ebGridsCoarsenedFine,
                         const Vector<RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>>& a_finerVoFs,
                         const Vector<int>&                                                    a_refRat,
                         const Vector<RealVect>&                                               a_dx,
                         const RealVect&                                                       a_probLo,
                         const int                                                             a_finestLevel,
                         const int                                                             a_radius) noexcept;

  /**
   * @brief Destructor
   */
  virtual ~EBAMRSurfaceDeposition() noexcept;

  /**
   * @brief Define function. Puts objects in usable state.
   * @param[in] a_ebGrids              Grids
   * @param[in] a_ebGridsCoarsenedFine Coarsened fine grids. Entry lvl is level lvl+1 coarsened to level lvl.
   * @param[in] a_finerVoFs            Finer VoFs of the irregular VoFs of the coarsened fine grids, on their grids
   * (see PhaseRealm::getFinerVoFs).
   * @param[in] a_refRat               Refinement factory between levels
   * @param[in] a_dx                   Grid resolutions.
   * @param[in] a_probLo               Lower-left corner of physical domain.
   * @param[in] a_finestLevel          Finest grid level.
   * @param[in] a_radius               Deposition radius
   */
  virtual void
  define(const Vector<RefCountedPtr<EBLevelGrid>>&                             a_ebGrids,
         const Vector<RefCountedPtr<EBLevelGrid>>&                             a_ebGridsCoarsenedFine,
         const Vector<RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>>& a_finerVoFs,
         const Vector<int>&                                                    a_refRat,
         const Vector<RealVect>&                                               a_dx,
         const RealVect&                                                       a_probLo,
         const int                                                             a_finestLevel,
         const int                                                             a_radius) noexcept;

  /**
   * @brief Deposit the container-owned weight column of an SoA particle container onto the surface.
   * @details SoA overload of deposit; deposits the weight column (surface charge always deposits weight).
   * @param[in,out] a_meshData  Mesh data. Must be defined on cut-cells only.
   * @param[in]     a_particles SoA particles to deposit.
   * @tparam P      Payload type of the container.
   * @tparam Traits Column descriptor for the payload.
   * @note Throws an error if a particle is located on a grid cell that is NOT an irregular cell.
   */
  template <typename P, typename Traits>
  void
  deposit(EBAMRIVData& a_meshData, const ParticleContainer<P, Traits>& a_particles) const noexcept;

protected:
  /**
   * @brief Debug or not
   */
  bool m_debug;

  /**
   * @brief Is defined or not.
   */
  bool m_isDefined;

  /**
   * @brief Turn on/off chattiness
   */
  bool m_verbose;

  /**
   * @brief Lower-left corner of computational domain
   */
  RealVect m_probLo;

  /**
   * @brief Finest grid level
   */
  int m_finestLevel;

  /**
   * @brief Deposition radius
   */
  int m_radius;

  /**
   * @brief Grids on each level
   */
  Vector<RefCountedPtr<EBLevelGrid>> m_ebGrids;

  /**
   * @brief Coarsened grids.
   * @note m_ebGridsCoarsenedFine[i] contains the coarsening of m_ebGrids[i] and m_ebGridsCoarsenedFine[0] contains the
   * nullpointer
   */
  Vector<RefCountedPtr<EBLevelGrid>> m_ebGridsCoarsenedFine;

  /**
   * @brief Finer VoFs of the irregular VoFs of the coarsened fine grids.
   * @details Entry lvl lives on m_ebGridsCoarsenedFine[lvl].
   */
  Vector<RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>> m_finerVoFs;

  /**
   * @brief Refinement ratios between levels
   */
  Vector<int> m_refRat;

  /**
   * @brief Grid resolutions.
   */
  Vector<RealVect> m_dx;

  /**
   * @brief Deposition stencils for each irregular cell: the cut cells in its neighbourhood, each weighted by
   * 1/sum(alpha * A_x), where alpha is the stored boundary area of a cell in the neighbourhood and A_x the area of an
   * x-face.
   */
  Vector<RefCountedPtr<LayoutData<BaseIVFAB<VoFStencil>>>> m_depositionStencils;

  /**
   * @brief Stencils for interpolating coarse-grid data to the fine grid.
   * @details Entry lvl is defined on the valid cut cells of level lvl, and each stencil reads the coarse VoF on
   * m_ebGridsCoarsenedFine[lvl-1] that the fine VoF coarsens to.
   */
  Vector<RefCountedPtr<LayoutData<BaseIVFAB<VoFStencil>>>> m_coarseToFineStencils;

  /**
   * @brief Stencils for conservatively coarsening fine-grid data (in ghost cells) to the coarse grid.
   * @details Defined on the fine grid, for the cut cells of its ghost cells that no fine box holds. Each maps such a
   * VoF to the VoF it coarsens to on the coarsened fine grid.
   */
  Vector<RefCountedPtr<LayoutData<BaseIVFAB<VoFStencil>>>> m_fineToCoarseStencils;

  /**
   * @brief Data on each level.
   * @details Allocating this separately because we define Copiers that need a specific amount of ghost cells.
   */
  mutable EBAMRIVData m_data;

  /**
   * @brief Data on the coarsened fine grids.
   * @details Scratch for both directions between levels: addInvalidCoarseDataToFineData copies the coarse data here,
   * and addFineGhostDataToValidCoarData coarsens the fine data here.
   */
  mutable EBAMRIVData m_coarsenedFineData;

  /**
   * @brief Valid to valid copiers
   */
  Vector<Copier> m_validToValidCopiers;

  /**
   * @brief Level copier for adding data from valid+ghost -> valid.
   * @details Needed when adding ghost-deposited data back into valid cells
   */
  Vector<Copier> m_copierLevel;

  /**
   * @brief Copier for copying valid data from the coarse level to the valid cells of the coarsened fine level.
   */
  Vector<Copier> m_copierCoarToCoarsenedFine;

  /**
   * @brief Copier for copying data from the coarsened fine level to the coarse level.
   */
  Vector<Copier> m_copierCoarsenedFineToCoar;

  /**
   * @brief Define buffer data.
   */
  virtual void
  defineBuffers() noexcept;

  /**
   * @brief Define copiers
   */
  virtual void
  defineDataMotion() noexcept;

  /**
   * @brief Define deposition weights
   */
  virtual void
  defineDepositionStencils() noexcept;

  /**
   * @brief Define stencils for interpolating coarse-grid data to the fine grid
   */
  virtual void
  defineCoarseToFineStencils() noexcept;

  /**
   * @brief Define stencils for coarsening data in fine-grid ghost cells to the coarse grid.
   */
  virtual void
  defineFineToCoarseStencils() noexcept;

  /**
   * @brief Add the invalid coarse data (i.e., underneath the fine grid) to the fine level.
   * @details This does conservative interpolation to the fine grid. The coarse data is copied onto the coarsened fine
   * grids, and each valid fine cut cell reads the coarse VoF it coarsens to.
   */
  virtual void
  addInvalidCoarseDataToFineData() const noexcept;

  /**
   * @brief Add the ghosted fine-level data to the coarse data.
   * @details This does conservative coarsening of the fine-grid ghosted data to the coarse grid. This all takes place
   * on our buffer storage.
   */
  virtual void
  addFineGhostDataToValidCoarData() const noexcept;
};

#include <CD_NamespaceFooter.H>

#include <CD_EBAMRSurfaceDepositionImplem.H>

#endif
