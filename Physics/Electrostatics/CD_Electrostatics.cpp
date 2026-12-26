/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Electrostatics.cpp
 * @brief  Implementation of CD_Electrostatics.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_Electrostatics.H>
#include <CD_FieldStepper.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::Electrostatics;

void
Physics::Electrostatics::registerClasses()
{
  TimeStepper::registry().add("FieldStepper", nullptr, [](BuildContext& a_context) -> TimeStepper* {
    return new FieldStepper(a_context.type("stepper.field"));
  });
}

#include <CD_NamespaceFooter.H>
