/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrPlasma.cpp
 * @brief  Implementation of CD_CdrPlasma.H
 * @author Robert Marskar
 */

// Chombo includes
#include <MayDay.H>

// Our includes
#include <CD_BuildContext.H>
#include <CD_CdrLayout.H>
#include <CD_CdrPlasma.H>
#include <CD_CdrPlasmaGodunovStepper.H>
#include <CD_CdrPlasmaImExSdcStepper.H>
#include <CD_CdrPlasmaJSON.H>
#include <CD_CdrPlasmaStreamerTagger.H>
#include <CD_FieldSolver.H>
#include <CD_RtLayout.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::CdrPlasma;

/**
 * @brief Give a stepper its physics' solvers and the case's voltage.
 * @param[in,out] a_stepper Time stepper.
 * @param[in]     a_context Build context.
 */
static void
setupStepper(CdrPlasmaStepper& a_stepper, BuildContext& a_context)
{
  const RefCountedPtr<CdrPlasmaPhysics>& physics = a_stepper.getPhysics();

  RefCountedPtr<FieldSolver>          field = FieldSolver::registry().make(a_context.type("stepper.field"));
  RefCountedPtr<CdrLayout<CdrSolver>> cdr   = CdrLayout<CdrSolver>::make(physics->getCdrSpecies(),
                                                                       a_context.type("stepper.cdr"));

  // The radiative transfer block is required only when the physics has photon species, and is unread otherwise.
  const bool hasPhotons = physics->getRtSpecies().size() > 0;

  if (hasPhotons && !(a_context.has("stepper.rte"))) {
    MayDay::Error("CdrPlasma - the plasma model has photon species but the case has no stepper.rte block");
  }

  const std::string                 rteType = hasPhotons ? a_context.type("stepper.rte") : std::string();
  RefCountedPtr<RtLayout<RtSolver>> rte     = RtLayout<RtSolver>::make(physics->getRtSpecies(), rteType);

  a_stepper.setFieldSolver(field);
  a_stepper.setCdrSolvers(cdr);
  a_stepper.setRadiativeTransferSolvers(rte);

  if (a_context.has("voltage")) {
    a_stepper.setVoltage(a_context.voltage());
  }
}

void
Physics::CdrPlasma::registerClasses()
{
  CdrPlasmaPhysics::registry().add("CdrPlasmaJSON",
                                   &CdrPlasmaJSON::options(),
                                   [](BuildContext& a_context) -> CdrPlasmaPhysics* {
                                     const std::string path = "stepper.physics.chemistry";

                                     if (a_context.has(path)) {
                                       Case::active().markTreeRead(path);

                                       return new CdrPlasmaJSON(json::parse(a_context.value(path).dump()));
                                     }

                                     return new CdrPlasmaJSON();
                                   });

  TimeStepper::registry().add("CdrPlasmaGodunovStepper",
                              &CdrPlasmaGodunovStepper::options(),
                              [](BuildContext& a_context) -> TimeStepper* {
                                RefCountedPtr<CdrPlasmaPhysics> physics = CdrPlasmaPhysics::registry().make(
                                  a_context.type("stepper.physics"),
                                  a_context);

                                auto* stepper = new CdrPlasmaGodunovStepper(physics);

                                setupStepper(*stepper, a_context);

                                return stepper;
                              });

  TimeStepper::registry().add("CdrPlasmaImExSdcStepper",
                              &CdrPlasmaImExSdcStepper::options(),
                              [](BuildContext& a_context) -> TimeStepper* {
                                RefCountedPtr<CdrPlasmaPhysics> physics = CdrPlasmaPhysics::registry().make(
                                  a_context.type("stepper.physics"),
                                  a_context);

                                auto* stepper = new CdrPlasmaImExSdcStepper(physics);

                                setupStepper(*stepper, a_context);

                                return stepper;
                              });

  CellTagger::registry().add(
    "CdrPlasmaStreamerTagger",
    &CdrPlasmaStreamerTagger::options(),
    [](BuildContext& a_context) -> CellTagger* {
      const RefCountedPtr<CdrPlasmaStepper> stepper(a_context.stepper());

      if (stepper.isNull()) {
        MayDay::Error("CdrPlasmaStreamerTagger - the time stepper must be a CdrPlasma stepper");
      }

      return new CdrPlasmaStreamerTagger(stepper->getPhysics(), stepper, a_context.amr(), a_context.geometry());
    });
}

#include <CD_NamespaceFooter.H>
