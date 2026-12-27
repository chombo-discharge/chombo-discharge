/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ItoKMC.H
 * @brief  Declaration of the Physics::ItoKMC namespace
 * @author Robert Marskar
 */

#ifndef CD_ITOKMC_H
#define CD_ITOKMC_H

// Our includes
#include <CD_NamespaceHeader.H>

namespace Physics {
/**
 * @brief Namespace for the Ito-KMC plasma module.
 */
namespace ItoKMC {

/**
 * @brief Add the classes of the module to the registries.
 * @details Registers the time stepper ItoKMCGodunovStepper, the plasma physics ItoKMCJSON and the tagger
 * ItoKMCStreamerTagger. The stepper builds its physics from stepper.physics and takes its Ito, CDR, radiative
 * transfer and field solver types from stepper.ito, stepper.cdr, stepper.rte and stepper.field, and the case's
 * voltage as a function of t. ItoKMCJSON reads its chemistry from stepper.physics.chemistry, which holds the
 * content of a chemistry file, or from its chemistry file if the case gives none.
 */
void
registerClasses();
} // namespace ItoKMC
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
