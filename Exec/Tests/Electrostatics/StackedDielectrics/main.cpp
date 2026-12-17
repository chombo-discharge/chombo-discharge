/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Test of the permittivity of two touching dielectrics with different permittivities.
 * @author Robert Marskar
 */

// Two dielectric boxes with different permittivities that touch along one face, below a rod electrode. A cell inside
// one box next to the shared face is as close to the other box's surface as to its own, and it must take the
// permittivity of the box that contains it.
#include <CD_Driver.H>
#include <CD_FieldSolverGMG.H>
#include <CD_FieldStepper.H>
#include <CD_ComputationalGeometry.H>

using namespace ChomboDischarge;
using namespace Physics::Electrostatics;

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto timestepper = RefCountedPtr<FieldStepper<FieldSolverGMG>>(new FieldStepper<FieldSolverGMG>());
  auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

  engine->setupAndRun();

  ChomboDischarge::finalize();
}
