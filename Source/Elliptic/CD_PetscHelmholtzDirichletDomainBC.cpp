/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_PetscHelmholtzDirichletDomainBC.cpp
 * @brief  Implementation of CD_PetscHelmholtzDirichletDomainBC.H
 * @author Robert Marskar
 */

#ifdef CH_USE_PETSC

// Chombo includes
#include <CH_Timer.H>
#include <MayDay.H>

// Our includes
#include <CD_PetscHelmholtzDirichletDomainBC.H>
#include <CD_NamespaceHeader.H>

PetscHelmholtzDirichletDomainBC::PetscHelmholtzDirichletDomainBC() : m_useConstant(false), m_useFunction(false)
{
  CH_TIME("PetscHelmholtzDirichletDomainBC::PetscHelmholtzDirichletDomainBC()");
}

PetscHelmholtzDirichletDomainBC::PetscHelmholtzDirichletDomainBC(const Real a_value)
{
  CH_TIME("PetscHelmholtzDirichletDomainBC::PetscHelmholtzDirichletDomainBC(Real)");

  this->setValue(a_value);
}

PetscHelmholtzDirichletDomainBC::PetscHelmholtzDirichletDomainBC(
  const std::function<Real(const RealVect& a_pos)>& a_value)
{
  CH_TIME("PetscHelmholtzDirichletDomainBC::PetscHelmholtzDirichletDomainBC(std::function)");

  this->setValue(a_value);
}

PetscHelmholtzDirichletDomainBC::~PetscHelmholtzDirichletDomainBC()
{
  CH_TIME("PetscHelmholtzDirichletDomainBC::~PetscHelmholtzDirichletDomainBC");
}

void
PetscHelmholtzDirichletDomainBC::setValue(const Real a_value)
{
  CH_TIME("PetscHelmholtzDirichletDomainBC::setValue(Real)");

  m_useConstant   = true;
  m_useFunction   = false;
  m_constantValue = a_value;
}

void
PetscHelmholtzDirichletDomainBC::setValue(const std::function<Real(const RealVect& a_pos)>& a_value)
{
  CH_TIME("PetscHelmholtzDirichletDomainBC::setValue(std::function)");

  m_useConstant   = false;
  m_useFunction   = true;
  m_functionValue = a_value;
}

void
PetscHelmholtzDirichletDomainBC::getFaceFluxStencil(Real&       a_boundaryWeight,
                                                    VoFStencil& a_stencilCoar,
                                                    VoFStencil& a_stencil,
                                                    VoFStencil& a_stencilFine,
                                                    const int /*a_phase*/,
                                                    const int a_level,
                                                    const DataIndex& /*a_din*/,
                                                    const VolIndex&      a_vof,
                                                    const int            a_dir,
                                                    const Side::LoHiSide a_side) const
{
  CH_assert(m_isDefined);
  CH_assert(a_dir >= 0 && a_dir < SpaceDim);

  // The flux is s * (phi_B - phi)/(dx/2), with s = -1 on the low side and +1 on the high side.
  a_stencilCoar.clear();
  a_stencil.clear();
  a_stencilFine.clear();

  a_stencil.add(a_vof, -sign(a_side) * 2.0 / m_dx[a_level][a_dir]);

  a_boundaryWeight = sign(a_side) * 2.0 / m_dx[a_level][a_dir];
}

Real
PetscHelmholtzDirichletDomainBC::getBoundaryData(const int            a_phase,
                                                 const int            a_level,
                                                 const DataIndex&     a_din,
                                                 const VolIndex&      a_vof,
                                                 const int            a_dir,
                                                 const Side::LoHiSide a_side) const
{
  CH_assert(m_isDefined);
  CH_assert(a_dir >= 0 && a_dir < SpaceDim);

  Real value = 0.0;

  if (m_useConstant) {
    value = m_constantValue;
  }
  else if (m_useFunction) {
    value = m_functionValue(this->getBoundaryPosition(a_phase, a_level, a_din, a_vof, a_dir, a_side));
  }
  else {
    MayDay::Abort("PetscHelmholtzDirichletDomainBC::getBoundaryData -- value not set");
  }

  return value;
}

#include <CD_NamespaceFooter.H>

#endif
