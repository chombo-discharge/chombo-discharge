/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/*
  @file   CD_EBHelmholtzEBBC.H
  @brief  Declaration of a base boundary condition class for EB boundary conditions in EBHelmholtzOp
  @author Robert Marskar
*/

#ifndef CD_EBHELMHOLTZEBBC_H
#define CD_EBHELMHOLTZEBBC_H

// Chombo includes
#include <EBLevelGrid.H>
#include <RefCountedPtr.H>
#include <LevelData.H>
#include <BaseIVFAB.H>

// Our includes
#include <CD_Location.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Base class for passing EB boundary conditions into EBHelmholtzOp.
 */
class EBHelmholtzEBBC
{
public:
  /**
   * @brief Alias to cut down on typing
   */
  using AmrMask = RefCountedPtr<LevelData<BaseFab<bool>>>;

  /**
   * @brief Default constructor.
   */
  EBHelmholtzEBBC();

  /**
   * @brief Destructor
   */
  virtual ~EBHelmholtzEBBC();

  /**
   * @brief Disallowed -- don't see why you would need it.
   */
  EBHelmholtzEBBC(const EBHelmholtzEBBC& a_other) = delete;

  /**
   * @brief Disallowed - don't see why you would need it.
   */
  EBHelmholtzEBBC&
  operator=(const EBHelmholtzEBBC& a_other) = delete;

  /**
   * @brief Define function that is called by EBHelmholtzOp
   * @param[in] a_dataLocation Specification of data centering
   * @param[in] a_eblg         Grid where this object is defined.
   * @param[in] a_validCells   Valid grid cells (might be null pointer)
   * @param[in] a_probLo       Lower-left corner of computational domain. Required if BC objects needs physical
   * position.
   * @param[in] a_dx           Grid resolution in each direction.
   * @param[in] a_ghostCF      Number of ghost cells that are filled across CF interface.
   */
  void
  define(const Location::Cell a_dataLocation,
         const EBLevelGrid&   a_eblg,
         const AmrMask&       a_validCells,
         const RealVect&      a_probLo,
         const RealVect&      a_dx,
         const int            a_ghostCF);

  /**
   * @brief Apply the EB flux. This is the version that is called by EBHelmholtzOp.
   * @param[in,out] a_vofit             Iterator for cut-cells
   * @param[in]    a_Lphi              Operator kappa*L(phi)
   * @param[in]    a_phi               Phi, cell-centered.
   * @param[in]    a_Bcoef             EB-centered B-coefficient
   * @param[in]    a_dit               Data index
   * @param[in]    a_beta              Beta. Passed in from operator.
   * @param[in]    a_homogeneousPhysBC Homogeneous BC or not.
   */
  virtual void
  applyEBFlux(VoFIterator&           a_vofit,
              EBCellFAB&             a_Lphi,
              const EBCellFAB&       a_phi,
              const BaseIVFAB<Real>& a_Bcoef,
              const DataIndex&       a_dit,
              const Real&            a_beta,
              const bool&            a_homogeneousPhysBC) const = 0;

  /**
   * @brief Get the stencil for computing the finite-volume approximation to kappa*Div(F).
   * @details The finite volume approximation to kappa*Div(F) is sum(Fluxes)/dx. This routine should return the flux on
   * the EB, i.e. (B*dphi/dn)/dx. The derivative can be written dphi/dn = w0*phi0 + sum(wi*phi(i)) where phi0 is a
   * boundary weight and phi(i) are grid points. This routine should return the stencil B*wi*phi(i).
   * @note    Multiplication by beta is done in the operator.
   * @return Grad phi stencils
   */
  const LayoutData<BaseIVFAB<VoFStencil>>&
  getGradPhiStencils() const;

protected:
  /**
   * @brief Component that everything is defined for. Always have m_comp = 0
   */
  constexpr static int m_comp = 0;

  /**
   * @brief Number of components. Always have m_nComp = 1
   */
  constexpr static int m_nComp = 1;

  /**
   * @brief Data centering
   */
  Location::Cell m_dataLocation;

  /**
   * @brief Number of ghost cells that were filled across CF interface
   */
  int m_ghostCF;

  /**
   * @brief Grid resolution
   */
  RealVect m_dx;

  /**
   * @brief Lower-left corner of computational domain
   */
  RealVect m_probLo;

  /**
   * @brief Level grid
   */
  EBLevelGrid m_eblg;

  /**
   * @brief Valid grid cells
   */
  RefCountedPtr<LevelData<BaseFab<bool>>> m_validCells;

  /**
   * @brief Stencils for computing the flux on a single level. This is a single-level object.
   */
  LayoutData<BaseIVFAB<VoFStencil>> m_gradPhiStencils;

  /**
   * @brief User define function.
   */
  virtual void
  define() = 0;

  /**
   * @brief Check if stencil is valid.
   * @details This routine makes sure that the stencil a_stencil does not reach over the CF interface and into ghost
   * cells that do not have valid data.
   * @param[in] a_stencil Stencil
   * @param[in] a_dit     Data index
   * @return True if stencil valid c f, false otherwise
   */
  inline bool
  isStencilValidCF(const VoFStencil& a_stencil, const DataIndex& a_dit) const;

  /**
   * @brief Returns physical position at the boundary
   * @return Boundary position
   * @param[in,out] a_vof Description
   * @param[in,out] a_dit Description
   */
  inline RealVect
  getBoundaryPosition(const VolIndex& a_vof, const DataIndex& a_dit) const;

  /**
   * @brief Apply stencil to data holder and return result
   * @return Stencil weight
   * @param[in,out] a_stencil Description
   * @param[in,out] a_phi Description
   */
  inline Real
  applyStencil(const VoFStencil& a_stencil, const EBCellFAB& a_phi) const;
};

#include <CD_NamespaceFooter.H>

#include <CD_EBHelmholtzEBBCImplem.H>

#endif
