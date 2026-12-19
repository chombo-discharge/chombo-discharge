/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Geometry.cpp
 * @brief  Implementation of CD_Geometry.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_Geometry.H>
#include <CD_GeometryStepper.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::Geometry;

void
Physics::Geometry::registerClasses()
{
  TimeStepper::registry().add("GeometryStepper",
                              &GeometryStepper::options(),
                              [](BuildContext& /*a_context*/) -> TimeStepper* {
                                return new GeometryStepper();
                              });
}

#include <CD_NamespaceFooter.H>
