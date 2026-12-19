/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MeshODE.H
 * @brief  Declaration of the Physics::MeshODE namespace
 * @author Robert Marskar
 */

#ifndef CD_MESHODE_H
#define CD_MESHODE_H

// Our includes
#include <CD_NamespaceHeader.H>

namespace Physics {
/**
 * @brief Namespace for physics that solve ordinary differential equations in each cell of the mesh.
 */
namespace MeshODE {

/**
 * @brief Add the classes of the module to the registries.
 * @details Adds MeshODEStepper to TimeStepper::registry(). The stepper block may replace the initial data with
 * initial_data, a list of function settings of the position pos, and the right-hand side with rhs, a list of
 * function settings of the time t and the components y0, y1, ..., with one entry per component.
 */
void
registerClasses();
} // namespace MeshODE
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
