/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RunCase.cpp
 * @brief  Implementation of CD_RunCase.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>
#include <MayDay.H>

// Our includes
#include <CD_Random.H>
#include <CD_RunCase.H>
#include <CD_Initialize.H>
#include <CD_BuildContext.H>
#include <CD_TimeStepper.H>
#include <CD_CellTagger.H>
#include <CD_Driver.H>
#include <CD_NamespaceHeader.H>

void
runCase()
{
  CH_TIME("runCase");

  if (dischargeCase == nullptr) {
    MayDay::Error("runCase - this program runs a case: pass a .json file");
  }

  if (dischargeApplicationOptions != nullptr) {
    const Case::Json& json = dischargeCase->json();

    dischargeApplicationOptions->validate(json.contains("app") ? json["app"] : Case::Json::object(), "app");
  }

  // Seed the random number generator before any class is built, since some draw random numbers when constructed.
  Random::seed();

  auto geometry = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr      = RefCountedPtr<AmrMesh>(new AmrMesh());

  BuildContext context(dischargeCase->json(), amr, geometry);

  const RefCountedPtr<TimeStepper> stepper = TimeStepper::registry().make(context.type("stepper"), context);

  context.setStepper(stepper);

  RefCountedPtr<CellTagger> tagger;

  if (context.hasBlock("stepper.tagger")) {
    tagger = CellTagger::registry().make(context.type("stepper.tagger"), context);
  }

  auto driver = RefCountedPtr<Driver>(new Driver(geometry, stepper, amr, tagger));

  driver->setupAndRun();
}

#include <CD_NamespaceFooter.H>
