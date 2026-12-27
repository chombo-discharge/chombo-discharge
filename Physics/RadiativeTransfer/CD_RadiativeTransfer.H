/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RadiativeTransfer.H
 * @brief  Declaration of the Physics::RadiativeTransfer namespace
 * @author Robert Marskar
 */

#ifndef CD_RADIATIVETRANSFER_H
#define CD_RADIATIVETRANSFER_H

// Our includes
#include <CD_NamespaceHeader.H>

namespace Physics {
/**
 * @brief Namespace for radiative transfer physics: a time stepper that solves for the radiative transfer of one
 * species.
 */
namespace RadiativeTransfer {

/**
 * @brief Add the classes of the module to the registries.
 * @details Adds RadiativeTransferStepper to TimeStepper::registry(). Its radiative transfer solver is the class
 * named by stepper.rte.type.
 */
void
registerClasses();
} // namespace RadiativeTransfer
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
