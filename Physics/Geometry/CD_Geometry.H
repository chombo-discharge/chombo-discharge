/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Geometry.H
 * @brief  Declaration of the Physics::Geometry namespace
 * @author Robert Marskar
 */

#ifndef CD_GEOMETRY_H
#define CD_GEOMETRY_H

// Our includes
#include <CD_NamespaceHeader.H>

namespace Physics {
/**
 * @brief Namespace for the geometry-only module, which generates the mesh and the cut cells and advances nothing.
 */
namespace Geometry {

/**
 * @brief Add the classes of the module to the registries.
 * @details Registers GeometryStepper, which has no options.
 */
void
registerClasses();
} // namespace Geometry
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
