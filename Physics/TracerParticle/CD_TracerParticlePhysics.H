/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_TracerParticlePhysics.H
 * @brief  Documentation of Physics/TracerParticle namespace
 * @author Robert Marskar
 */

#ifndef CD_TRACERPARTICLEPHYSICS_H
#define CD_TRACERPARTICLEPHYSICS_H

// Our includes
#include <CD_NamespaceHeader.H>

namespace Physics {
/**
 * @brief Namespace for encapsulating physics code for tracer particles
 */
namespace TracerParticle {

/**
 * @brief Add the classes of the module to the registries.
 * @details Adds TracerParticleStepper with the particle type TracerParticle to TimeStepper::registry() as
 * TracerParticleStepper.
 */
void
registerClasses();
} // namespace TracerParticle
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
