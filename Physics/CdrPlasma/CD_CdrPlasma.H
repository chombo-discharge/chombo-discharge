/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrPlasma.H
 * @brief  Declaration of the CdrPlasma namespace
 * @author Robert Marskar
 */

#ifndef CD_CDRPLASMA_H
#define CD_CDRPLASMA_H

// Our includes
#include <CD_NamespaceHeader.H>

namespace Physics {

/**
 * @brief Namespace for encapsulating CDR plasma physics.
 * @details This namespace contains a physics module for simulating weakly ionized plasmas
 * in the drift-diffusion (CDR) approximation, self-consistently coupled to Poisson's equation
 * for the electric field and to radiative transfer equations for photoionization. It includes
 * abstract and concrete time steppers, cell taggers, plasma kinetics interfaces, and JSON-driven
 * plasma models.
 */
namespace CdrPlasma {

/**
 * @brief Add the classes of the module to the registries.
 * @details Registers the time steppers CdrPlasmaGodunovStepper and CdrPlasmaImExSdcStepper, the plasma physics
 * CdrPlasmaJSON and the tagger CdrPlasmaStreamerTagger. A stepper builds its physics from stepper.physics, its
 * field solver from stepper.field, its CDR solvers from stepper.cdr and its radiative transfer solvers from
 * stepper.rte, and takes the case's voltage as a function of t. CdrPlasmaJSON reads its chemistry from
 * stepper.physics.chemistry, which holds the content of a chemistry file, or from its chemistry file if the
 * case gives none.
 */
void
registerClasses();
} // namespace CdrPlasma
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
