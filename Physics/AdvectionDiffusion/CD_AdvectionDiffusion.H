/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_AdvectionDiffusion.H
 * @brief  Declaration of the AdvectionDiffusion namespace
 * @author Robert Marskar
 */

#ifndef CD_ADVECTIONDIFFUSION_H
#define CD_ADVECTIONDIFFUSION_H

// Our includes
#include <CD_NamespaceHeader.H>

namespace Physics {
/**
 * @brief Namespace for encapsulating advection-diffusion physics.
 * @details This namespace contains a simple model for advection-diffusion of a passive scalar on an adaptive mesh.
 * It includes a time stepper, a species definition, and a cell tagger.
 */
namespace AdvectionDiffusion {

/**
 * @brief Add the classes of the module to the registries.
 * @details Adds AdvectionDiffusionStepper to TimeStepper::registry() as AdvectionDiffusion, with the CDR solver
 * named by stepper.cdr.type, and AdvectionDiffusionTagger to CellTagger::registry(). The tagger reads its options
 * from the stepper block. The function settings initial_data, velocity and diffusion_coefficient of the stepper
 * block, functions of the position pos, replace the stepper's initial data, velocity and diffusion coefficient.
 */
void
registerClasses();
} // namespace AdvectionDiffusion
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
