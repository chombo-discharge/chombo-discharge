/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrPlasmaPhysics.cpp
 * @brief  Implementation of CD_CdrPlasmaPhysics.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_BuildContext.H>
#include <CD_CdrPlasmaPhysics.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::CdrPlasma;

Registry<CdrPlasmaPhysics, BuildContext&>&
CdrPlasmaPhysics::registry()
{
  static Registry<CdrPlasmaPhysics, BuildContext&> registry("plasma physics");

  return registry;
}

#include <CD_NamespaceFooter.H>
