/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RadiativeTransferSpecies.cpp
 * @brief  Implementation of CD_RadiativeTransferSpecies.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_RadiativeTransferSpecies.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::RadiativeTransfer;

RadiativeTransferSpecies::RadiativeTransferSpecies(const Real a_kappa)
{
  CH_TIME("RadiativeTransferSpecies::RadiativeTransferSpecies");

  m_name = "RadiativeTransferSpecies";

  // Set the spatially varying absorption coefficient to a constant.
  m_kappa = [a_kappa](const RealVect& /*a_pos*/) -> Real {
    return a_kappa;
  };
}

RadiativeTransferSpecies::~RadiativeTransferSpecies()
{
  CH_TIME("RadiativeTransferSpecies::~RadiativeTransferSpecies");
}

Real
RadiativeTransferSpecies::getAbsorptionCoefficient(const RealVect& a_pos) const
{
  return m_kappa(a_pos);
}

#include <CD_NamespaceFooter.H>
