/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/*
  @file   CD_EBHelmholtzEBBC.cpp
  @brief  Implementation of CD_EBHelmholtzEBBC.H
  @author Robert Marskar
*/

// Chombo includes
#include <EBCellFactory.H>
#include <CH_Timer.H>

// Our includes
#include <CD_EBHelmholtzEBBC.H>
#include <CD_NamespaceHeader.H>

constexpr int EBHelmholtzEBBC::m_comp;
constexpr int EBHelmholtzEBBC::m_nComp;

EBHelmholtzEBBC::EBHelmholtzEBBC()
{
  CH_TIME("EBHelmholtzEBBC::EBHelmholtzEBBC()");
}

EBHelmholtzEBBC::~EBHelmholtzEBBC()
{
  CH_TIME("EBHelmholtzEBBC::~EBHelmholtzEBBC()");
}

void
EBHelmholtzEBBC::define(const Location::Cell a_dataLocation,
                        const EBLevelGrid&   a_eblg,
                        const AmrMask&       a_validCells,
                        const RealVect&      a_probLo,
                        const RealVect&      a_dx,
                        const int            a_ghostCF)
{
  CH_TIME("EBHelmholtzEBBC::define");

  CH_assert(a_dx > RealVect::Zero);
  CH_assert(a_ghostCF >= 0);

  m_dataLocation = a_dataLocation;
  m_eblg         = a_eblg;
  m_validCells   = a_validCells;
  m_probLo       = a_probLo;
  m_dx           = a_dx;
  m_ghostCF      = a_ghostCF;

  this->define();
}

const LayoutData<BaseIVFAB<VoFStencil>>&
EBHelmholtzEBBC::getGradPhiStencils() const
{
  CH_TIME("EBHelmholtzEBBC::getGradPhiStencils()");

  return m_gradPhiStencils;
}

#include <CD_NamespaceFooter.H>
