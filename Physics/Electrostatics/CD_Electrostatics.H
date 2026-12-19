/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Electrostatics.H
 * @brief  Declaration of the Physics::Electrostatics namespace
 * @author Robert Marskar
 */

#ifndef CD_ELECTROSTATICS_H
#define CD_ELECTROSTATICS_H

// Our includes
#include <CD_NamespaceHeader.H>

namespace Physics {
/**
 * @brief Namespace for encapsulating physics code for electrostatic problems
 */
namespace Electrostatics {

/**
 * @brief Add the classes of the module to the registries.
 * @details Adds FieldStepper to TimeStepper::registry(). Its field solver is the class named by stepper.field.type.
 */
void
registerClasses();
} // namespace Electrostatics
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
