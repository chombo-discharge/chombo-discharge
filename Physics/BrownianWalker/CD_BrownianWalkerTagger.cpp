/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_BrownianWalkerTagger.cpp
 * @brief  Implementation of CD_BrownianWalkerTagger.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_BrownianWalkerTagger.H>
#include <CD_DataOps.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::BrownianWalker;

BrownianWalkerTagger::BrownianWalkerTagger(RefCountedPtr<ItoSolver>& a_solver, RefCountedPtr<AmrMesh>& a_amr)
  : m_solver(a_solver), m_amr(a_amr)
{
  CH_TIME("BrownianWalkerTagger::BrownianWalkerTagger");

  m_name      = "BrownianWalker";
  m_verbosity = -1;
}

BrownianWalkerTagger::~BrownianWalkerTagger()
{
  CH_TIME("BrownianWalkerTagger::~BrownianWalkerTagger");
}

void
BrownianWalkerTagger::regrid()
{
  CH_TIME("BrownianWalkerTagger::regrid");
}

const Options&
BrownianWalkerTagger::options()
{
  static const Options table = CellTagger::baseOptions("BrownianWalkerTagger",
                                                       "Refines where the particle density is large")
                                 .add<Real>("refine_magn", "Refine where the density exceeds this");

  return table;
}

void
BrownianWalkerTagger::parseOptions()
{
  CH_TIME("BrownianWalkerTagger::parseOptions");

  this->readCaseBlock(BrownianWalkerTagger::options(), "BrownianWalkerTagger");

  m_refMagn = this->option<Real>("refine_magn");

  this->parseBuffer();
}

bool
BrownianWalkerTagger::tagCells(EBAMRTags& /*a_tags*/)
{
  return true;
}

#include <CD_NamespaceFooter.H>
