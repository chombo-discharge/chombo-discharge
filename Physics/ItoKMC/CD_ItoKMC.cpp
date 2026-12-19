/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ItoKMC.cpp
 * @brief  Implementation of CD_ItoKMC.H
 * @author Robert Marskar
 */

// Chombo includes
#include <MayDay.H>

// Our includes
#include <CD_ItoKMC.H>
#include <CD_BuildContext.H>
#include <CD_ItoKMCBackgroundEvaluator.H>
#include <CD_ItoKMCGodunovStepper.H>
#include <CD_ItoKMCJSON.H>
#include <CD_ItoKMCStreamerTagger.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::ItoKMC;

void
Physics::ItoKMC::registerClasses()
{
  ItoKMCPhysics::registry().add("ItoKMCJSON", &ItoKMCJSON::options(), [](BuildContext& a_context) -> ItoKMCPhysics* {
    const std::string path = "stepper.physics.chemistry";

    if (a_context.has(path)) {
      Case::active().markTreeRead(path);

      return new ItoKMCJSON(nlohmann::json::parse(a_context.value(path).dump()));
    }

    return new ItoKMCJSON();
  });

  TimeStepper::registry().add("ItoKMCGodunovStepper",
                              &ItoKMCGodunovStepper::options(),
                              [](BuildContext& a_context) -> TimeStepper* {
                                RefCountedPtr<ItoKMCPhysics> physics = ItoKMCPhysics::registry().make(
                                  a_context.type("stepper.physics"),
                                  a_context);

                                // A solver block may be absent when the plasma model has no species for it.
                                const auto solverType = [&a_context](const std::string& a_path) -> std::string {
                                  return a_context.has(a_path) ? a_context.type(a_path) : std::string();
                                };

                                auto* stepper = new ItoKMCGodunovStepper(physics,
                                                                         solverType("stepper.ito"),
                                                                         solverType("stepper.cdr"),
                                                                         solverType("stepper.rte"),
                                                                         a_context.type("stepper.field"),
                                                                         true);

                                if (a_context.has("voltage")) {
                                  stepper->setVoltage(a_context.voltage());
                                }

                                return stepper;
                              });

  TimeStepper::registry().add("ItoKMCBackgroundEvaluator",
                              &ItoKMCBackgroundEvaluator::options(),
                              [](BuildContext& a_context) -> TimeStepper* {
                                RefCountedPtr<ItoKMCPhysics> physics = ItoKMCPhysics::registry().make(
                                  a_context.type("stepper.physics"),
                                  a_context);

                                // A solver block may be absent when the plasma model has no species for it.
                                const auto solverType = [&a_context](const std::string& a_path) -> std::string {
                                  return a_context.has(a_path) ? a_context.type(a_path) : std::string();
                                };

                                auto* stepper = new ItoKMCBackgroundEvaluator(physics,
                                                                              solverType("stepper.ito"),
                                                                              solverType("stepper.cdr"),
                                                                              solverType("stepper.rte"),
                                                                              a_context.type("stepper.field"));

                                if (a_context.has("voltage")) {
                                  stepper->setVoltage(a_context.voltage());
                                }

                                return stepper;
                              });

  CellTagger::registry().add("ItoKMCStreamerTagger",
                             &ItoKMCStreamerTagger::options(),
                             [](BuildContext& a_context) -> CellTagger* {
                               const RefCountedPtr<ItoKMCStepper> stepper(a_context.stepper());

                               if (stepper.isNull()) {
                                 MayDay::Error("ItoKMCStreamerTagger - the time stepper must be an ItoKMC stepper");
                               }

                               return new ItoKMCStreamerTagger(stepper->getPhysics(), stepper, a_context.amr());
                             });
}

#include <CD_NamespaceFooter.H>
