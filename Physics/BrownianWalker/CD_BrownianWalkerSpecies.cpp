/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_BrownianWalkerSpecies.cpp
 * @brief  Implementation of CD_BrownianWalkerSpecies.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_ParticleManagement.H>
#include <CD_BrownianWalkerSpecies.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::BrownianWalker;

BrownianWalkerSpecies::BrownianWalkerSpecies(const Options& a_options, const Case::Json& a_block)
{
  CH_TIME("BrownianWalkerSpecies::BrownianWalkerSpecies");

  m_name         = "scalar species";
  m_chargeNumber = 0;
  m_isDiffusive  = a_options.value<bool>(a_block, "diffusion");
  m_isMobile     = a_options.value<bool>(a_block, "advection");
  m_numParticles = a_options.value<int>(a_block, "num_particles");
  m_blobRadius   = a_options.value<Real>(a_block, "blob_radius");
  m_blobCenter   = a_options.value<RealVect>(a_block, "blob_center");

  // Draw initial particles
  this->drawInitParticles();
}

BrownianWalkerSpecies::~BrownianWalkerSpecies()
{
  CH_TIME("BrownianWalkerSpecies::~BrownianWalkerSpecies");
}

void
BrownianWalkerSpecies::drawInitParticles()
{
  CH_TIME("BrownianWalkerSpecies::drawInitParticles");

  // Draw Gaussian particles and set weights to 1
  ParticleManagement::drawGaussianParticles(m_initialParticles, m_numParticles, m_blobCenter, m_blobRadius);

  double* w = m_initialParticles.weightColumn();

  ParticleLoops::loop(m_initialParticles, [&](std::size_t i) {
    w[i] = 1.0;
  });
}

#include <CD_NamespaceFooter.H>
