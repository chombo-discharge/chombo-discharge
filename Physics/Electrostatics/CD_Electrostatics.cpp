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
  TimeStepper::registry().add("FieldStepper", &FieldStepper::options(), [](BuildContext& a_context) -> TimeStepper* {
    auto* stepper = new FieldStepper(a_context.type("stepper.field"));

    if (a_context.has("voltage")) {
      stepper->setVoltage(a_context.voltage());
    }

    if (a_context.hasBlock("stepper.rho")) {
      const auto rho = a_context.scalarFunctionOfPosition("stepper.rho");

      stepper->setRho(rho, phase::gas);
      stepper->setRho(rho, phase::solid);
    }

    if (a_context.hasBlock("stepper.sigma")) {
      stepper->setSigma(a_context.scalarFunctionOfPosition("stepper.sigma"));
    }

    return stepper;
  });
}

#include <CD_NamespaceFooter.H>
