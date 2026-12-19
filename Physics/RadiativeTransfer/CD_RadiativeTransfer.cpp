/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RadiativeTransfer.cpp
 * @brief  Implementation of CD_RadiativeTransfer.H
 * @author Robert Marskar
 */

// Chombo includes
#include <MayDay.H>

// Our includes
#include <CD_RadiativeTransfer.H>
#include <CD_RadiativeTransferStepper.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::RadiativeTransfer;

void
Physics::RadiativeTransfer::registerClasses()
{
  TimeStepper::registry().add("RadiativeTransferStepper",
                              &RadiativeTransferStepper::options(),
                              [](BuildContext& a_context) -> TimeStepper* {
                                return new RadiativeTransferStepper(a_context.type("stepper.rte"));
                              });
}

#include <CD_NamespaceFooter.H>
