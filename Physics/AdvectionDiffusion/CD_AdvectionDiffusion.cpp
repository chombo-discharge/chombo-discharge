/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_AdvectionDiffusion.cpp
 * @brief  Implementation of CD_AdvectionDiffusion.H
 * @author Robert Marskar
 */

// Chombo includes
#include <MayDay.H>

// Our includes
#include <CD_AdvectionDiffusion.H>
#include <CD_AdvectionDiffusionStepper.H>
#include <CD_AdvectionDiffusionTagger.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::AdvectionDiffusion;

void
Physics::AdvectionDiffusion::registerClasses()
{
  TimeStepper::registry().add(
    "AdvectionDiffusion",
    &AdvectionDiffusionStepper::options(),
    [](BuildContext& a_context) -> TimeStepper* {
      RefCountedPtr<CdrSolver> solver = CdrSolver::registry().make(a_context.type("stepper.cdr"));

      auto* stepper = new AdvectionDiffusionStepper(solver);

      if (a_context.hasBlock("stepper.initial_data")) {
        stepper->setInitialData(a_context.scalarFunctionOfPosition("stepper.initial_data"));
      }

      if (a_context.hasBlock("stepper.velocity")) {
        stepper->setVelocity(a_context.vectorFunctionOfPosition("stepper.velocity"));
      }

      if (a_context.hasBlock("stepper.diffusion_coefficient")) {
        stepper->setDiffusionCoefficient(a_context.scalarFunctionOfPosition("stepper.diffusion_coefficient"));
      }

      return stepper;
    });

  CellTagger::registry().add(
    "AdvectionDiffusionTagger",
    &AdvectionDiffusionTagger::options(),
    [](BuildContext& a_context) -> CellTagger* {
      const auto* stepper = dynamic_cast<const AdvectionDiffusionStepper*>(&(*a_context.stepper()));

      if (stepper == nullptr) {
        MayDay::Error("AdvectionDiffusionTagger - the time stepper must be AdvectionDiffusion");
      }

      RefCountedPtr<CdrSolver> solver = stepper->getSolver();
      RefCountedPtr<AmrMesh>   amr    = a_context.amr();

      return new AdvectionDiffusionTagger(solver, amr);
    });
}

#include <CD_NamespaceFooter.H>
