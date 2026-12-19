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
#include <CD_BrownianWalkerTagger.H>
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

  CellTagger::registry().add("BrownianWalkerTagger",
                             &BrownianWalkerTagger::options(),
                             [](BuildContext& a_context) -> CellTagger* {
                               const auto* stepper = dynamic_cast<const BrownianWalkerStepper*>(
                                 &(*a_context.stepper()));

                               if (stepper == nullptr) {
                                 MayDay::Error("BrownianWalkerTagger - the time stepper must be BrownianWalker");
                               }

                               RefCountedPtr<ItoSolver> solver = stepper->getSolver();
                               RefCountedPtr<AmrMesh>   amr    = a_context.amr();

                               return new BrownianWalkerTagger(solver, amr);
                             });
}

#include <CD_NamespaceFooter.H>
