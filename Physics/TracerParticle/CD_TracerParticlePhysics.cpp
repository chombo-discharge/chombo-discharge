/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_TracerParticlePhysics.cpp
 * @brief  Implementation of CD_TracerParticlePhysics.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_TracerParticlePhysics.H>
#include <CD_TracerParticleStepper.H>
#include <CD_TracerParticle.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::TracerParticle;

void
Physics::TracerParticle::registerClasses()
{
  TimeStepper::registry().add("TracerParticleStepper",
                              &TracerParticleStepper<ChomboDischarge::TracerParticle>::options(),
                              [](BuildContext& /*a_context*/) -> TimeStepper* {
                                return new TracerParticleStepper<ChomboDischarge::TracerParticle>();
                              });
}

#include <CD_NamespaceFooter.H>
