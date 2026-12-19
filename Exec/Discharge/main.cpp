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
#include <CD_BrownianWalker.H>
#include <CD_CdrPlasma.H>
#include <CD_DischargeInception.H>
#include <CD_Electrostatics.H>
#include <CD_Geometry.H>
#include <CD_ItoKMC.H>
#include <CD_MeshODE.H>
#include <CD_RadiativeTransfer.H>
#include <CD_TracerParticlePhysics.H>

using namespace ChomboDischarge;

int
main(int argc, char* argv[])
{
  Physics::AdvectionDiffusion::registerClasses();
  Physics::BrownianWalker::registerClasses();
  Physics::CdrPlasma::registerClasses();
  Physics::DischargeInception::registerClasses();
  Physics::Electrostatics::registerClasses();
  Physics::Geometry::registerClasses();
  Physics::ItoKMC::registerClasses();
  Physics::MeshODE::registerClasses();
  Physics::RadiativeTransfer::registerClasses();
  Physics::TracerParticle::registerClasses();

  ChomboDischarge::initialize(argc, argv);

  runCase();

  ChomboDischarge::finalize();
}
