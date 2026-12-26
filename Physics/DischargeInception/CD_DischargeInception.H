/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_DischargeInception.H
 * @brief  Declaration of the Physics::DischargeInception namespace
 * @author Robert Marskar
 */

#ifndef CD_DISCHARGEINCEPTION_H
#define CD_DISCHARGEINCEPTION_H

// Our includes
#include <CD_NamespaceHeader.H>

namespace Physics {
/**
 * @brief Namespace for the discharge inception module.
 */
namespace DischargeInception {

/**
 * @brief Add the classes of the module to the registries.
 * @details Registers DischargeInceptionStepper and DischargeInceptionTagger. The model functions of the stepper are
 * function settings in stepper.physics: alpha, eta, background_rate, detachment_rate, field_emission and
 * secondary_emission of the field magnitude E and the position pos, ion_mobility and ion_diffusion of E, and
 * ion_density, rho and sigma of pos. A setting that is left out keeps the stepper's default, which is zero. The
 * voltage curve is the case's voltage, a function of t, and is one if the case has none.
 */
void
registerClasses();
} // namespace DischargeInception
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
