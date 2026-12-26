/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_GeometryStepper.cpp
 * @brief  Implementation of CD_GeometryStepper.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_GeometryStepper.H>
#include <CD_Case.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::Geometry;

GeometryStepper::GeometryStepper()
{
  CH_TIME("GeometryStepper::GeometryStepper");

  // The stepper has no options, but its block is checked for keys it does not have.
  Case::active().block("stepper", GeometryStepper::options(), "GeometryStepper");
}

GeometryStepper::~GeometryStepper() = default;

const Options&
GeometryStepper::options()
{
  static const Options table = Options("GeometryStepper", "Generates the geometry and the grids, and advances nothing");

  return table;
}

void
GeometryStepper::setupSolvers()
{}

void
GeometryStepper::allocate()
{}

void
GeometryStepper::initialData()
{}

void
GeometryStepper::postInitialize()
{}

void
GeometryStepper::postCheckpointSetup()
{}

void
GeometryStepper::registerRealms()
{}

void
GeometryStepper::registerOperators()
{}

#ifdef CH_USE_HDF5
void
GeometryStepper::writeCheckpointData(CheckpointData& a_checkpoint, const int a_lvl) const
{}
#endif

#ifdef CH_USE_HDF5
void
GeometryStepper::readCheckpointData(CheckpointData& a_checkpoint, const int a_lvl)
{}
#endif

Real
GeometryStepper::computeDt()
{
  return 0.0;
}

Real
GeometryStepper::advance(const Real /*a_dt*/)
{
  return std::numeric_limits<Real>::max();
}

void
GeometryStepper::synchronizeSolverTimes(const int a_step, const Real a_time, const Real a_dt)
{}

void
GeometryStepper::printStepReport()
{}

void
GeometryStepper::preRegrid(const int a_lmin, const int a_oldFinestLevel)
{}

void
GeometryStepper::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{}

void
GeometryStepper::postRegrid()
{}

#include <CD_NamespaceFooter.H>
