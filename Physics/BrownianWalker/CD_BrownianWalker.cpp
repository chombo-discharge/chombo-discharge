/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_BrownianWalker.cpp
 * @brief  Implementation of CD_BrownianWalker.H
 * @author Robert Marskar
 */

// Chombo includes
#include <MayDay.H>

// Our includes
#include <CD_BrownianWalker.H>
#include <CD_BrownianWalkerStepper.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::BrownianWalker;

void
Physics::BrownianWalker::registerClasses()
{
  TimeStepper::registry().add("BrownianWalker",
                              &BrownianWalkerStepper::options(),
                              [](BuildContext& a_context) -> TimeStepper* {
                                RefCountedPtr<ItoSolver> solver = ItoSolver::registry().make(
                                  a_context.type("stepper.ito"));

                                return new BrownianWalkerStepper(solver);
                              });
}

#include <CD_NamespaceFooter.H>
