/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  The program that runs cases with the classes of every module.
 * @author Robert Marskar
 */

// Our includes
#include <CD_Initialize.H>
#include <CD_RunCase.H>
#include <CD_AdvectionDiffusion.H>
#include <CD_Electrostatics.H>

using namespace ChomboDischarge;

int
main(int argc, char* argv[])
{
  Physics::AdvectionDiffusion::registerClasses();
  Physics::Electrostatics::registerClasses();

  ChomboDischarge::initialize(argc, argv);

  runCase();

  ChomboDischarge::finalize();
}
