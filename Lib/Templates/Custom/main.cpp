/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  A custom binary that runs cases with the classes of one physics module.
 * @author Robert Marskar
 */

// Our includes
#include <CD_Initialize.H>
#include <CD_RunCase.H>
#include <@HEADER@>

using namespace ChomboDischarge;

int
main(int argc, char* argv[])
{
  // Register the classes the cases may name, including classes of your own, before the case is read.
  Physics::DISCHARGE_NAMESPACE::registerClasses();

  ChomboDischarge::initialize(argc, argv);

  runCase();

  ChomboDischarge::finalize();
}
