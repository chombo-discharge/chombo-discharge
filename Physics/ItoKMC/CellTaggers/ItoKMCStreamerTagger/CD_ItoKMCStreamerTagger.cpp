/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ItoKMCStreamerTagger.cpp
 * @brief  Implementation of CD_ItoKMCStreamerTagger.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_ItoKMCStreamerTagger.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::ItoKMC;

ItoKMCStreamerTagger::ItoKMCStreamerTagger() noexcept
{
  CH_TIME("ItoKMCStreamerTagger::ItoKMCStreamerTagger");

  this->m_name         = "ItoKMCStreamerTagger";
  this->m_numTagFields = 2;
}

ItoKMCStreamerTagger::~ItoKMCStreamerTagger() noexcept
{}

ItoKMCStreamerTagger::ItoKMCStreamerTagger(const RefCountedPtr<ItoKMCPhysics>& a_physics,
                                           const RefCountedPtr<ItoKMCStepper>& a_timeStepper,
                                           const RefCountedPtr<AmrMesh>&       a_amr) noexcept
  : ItoKMCStreamerTagger()
{
  CH_TIME("ItoKMCStreamerTagger::ItoKMCStreamerTagger");
  if (this->m_verbosity > 5) {
    pout() << "ItoKMCStreamerTagger::ItoKMCStreamerTagger" << endl;
  }

  this->define(a_physics, a_timeStepper, a_amr);
}

const Options&
ItoKMCStreamerTagger::options()
{
  static const Options table = CellTagger::baseOptions(
                                 "ItoKMCStreamerTagger",
                                 "Refines where the field curvature or the ionization coefficient is large")
                                 .add<Real>("coarsen_curvature",
                                            "Cells may be coarsened where the field curvature |grad E| dx / E is below "
                                            "this value and alpha dx is below coarsen_alpha. The default leaves only "
                                            "the alpha criterion")
                                 .defaultValue(1.E99)
                                 .runtime()
                                 .add<Real>("refine_curvature",
                                            "Refine where the field curvature |grad E| dx / E exceeds this value. The "
                                            "default turns the curvature criterion off")
                                 .defaultValue(1.E99)
                                 .runtime()
                                 .add<Real>("refine_alpha",
                                            "Refine where alpha dx, the Townsend ionization coefficient times the "
                                            "largest grid spacing, exceeds this value")
                                 .defaultValue(1.0)
                                 .minimum(0.0)
                                 .runtime()
                                 .add<Real>("coarsen_alpha",
                                            "Cells may be coarsened where alpha dx is below this value and the field "
                                            "curvature is below coarsen_curvature")
                                 .defaultValue(0.2)
                                 .minimum(0.0)
                                 .runtime()
                                 .add<int>("min_coarsen_level",
                                           "Coarsest level on which the tagger coarsens cells. Levels coarser than "
                                           "this are kept")
                                 .defaultValue(0)
                                 .minimum(0)
                                 .runtime();

  return table;
}

void
ItoKMCStreamerTagger::parseOptions() noexcept
{
  CH_TIME("ItoKMCStreamerTagger::parseOptions");
  if (this->m_verbosity > 5) {
    pout() << "ItoKMCStreamerTagger::parseOptions" << endl;
  }

  this->readCaseBlock(ItoKMCStreamerTagger::options(), "ItoKMCStreamerTagger");
  this->parseVerbosity();
  this->parseTagBoxes();
  this->parseRefinementBoxes();
  this->parseBuffer();

  this->m_coarsenCurvature = this->option<Real>("coarsen_curvature");
  this->m_refineCurvature  = this->option<Real>("refine_curvature");
  this->m_refineAlpha      = this->option<Real>("refine_alpha");
  this->m_coarsenAlpha     = this->option<Real>("coarsen_alpha");
  this->m_maxCoarsenLevel  = this->option<int>("min_coarsen_level");
}

void
ItoKMCStreamerTagger::parseRuntimeOptions() noexcept
{
  CH_TIME("ItoKMCStreamerTagger::parseRuntimeOptions");
  if (this->m_verbosity > 5) {
    pout() << "ItoKMCStreamerTagger::parseRuntimeOptions" << endl;
  }

  this->readCaseBlock(ItoKMCStreamerTagger::options(), "ItoKMCStreamerTagger");
  this->parseVerbosity();
  this->parseTagBoxes();
  this->parseRefinementBoxes();
  this->parseBuffer();

  this->m_coarsenCurvature = this->option<Real>("coarsen_curvature");
  this->m_refineCurvature  = this->option<Real>("refine_curvature");
  this->m_refineAlpha      = this->option<Real>("refine_alpha");
  this->m_coarsenAlpha     = this->option<Real>("coarsen_alpha");
  this->m_maxCoarsenLevel  = this->option<int>("min_coarsen_level");
}

Vector<Real>
ItoKMCStreamerTagger::computeTagFields(const RealVect& a_pos,
                                       const Real      a_time,
                                       const RealVect& a_dx,
                                       const RealVect& a_E,
                                       const Real      a_minE,
                                       const Real      a_maxE,
                                       const RealVect& a_gradE,
                                       const Real      a_minGradE,
                                       const Real      a_maxGradE) const noexcept
{
  Vector<Real> tagFields(this->m_numTagFields);

  const Real E = a_E.vectorLength();
  tagFields[0] = E / a_maxE;
  tagFields[1] = this->m_physics->computeAlpha(E, a_pos) * a_dx[a_dx.maxDir(false)];
  tagFields[1] -= this->m_physics->computeEta(E, a_pos) * a_dx[a_dx.maxDir(false)];

  return tagFields;
}

bool
ItoKMCStreamerTagger::coarsenCell(const RealVect&         a_pos,
                                  const Real              a_time,
                                  const RealVect&         a_dx,
                                  const int               a_lvl,
                                  const Vector<Real>&     a_tagFields,
                                  const Vector<RealVect>& a_gradTagFields) const noexcept
{
  bool coarsen = false;

  if (a_lvl >= m_maxCoarsenLevel) {
    const Real     E       = a_tagFields[0];
    const Real     alphaDx = a_tagFields[1];
    const RealVect gradE   = a_gradTagFields[0];

    const bool coarsenCurv  = gradE.vectorLength() * a_dx[a_dx.maxDir(false)] / E < m_coarsenCurvature;
    const bool coarsenAlpha = alphaDx < m_coarsenAlpha;

    coarsen = coarsenCurv && coarsenAlpha;
  }
  else {
    coarsen = false;
  }

  return coarsen;
}

bool
ItoKMCStreamerTagger::refineCell(const RealVect& /*a_pos*/,
                                 const Real /*a_time*/,
                                 const RealVect& a_dx,
                                 const int /*a_lvl*/,
                                 const Vector<Real>&     a_tagFields,
                                 const Vector<RealVect>& a_gradTagFields) const noexcept
{
  const Real     E       = a_tagFields[0];
  const Real     alphaDx = a_tagFields[1];
  const RealVect gradE   = a_gradTagFields[0];

  const bool refineCurv  = gradE.vectorLength() * a_dx[a_dx.maxDir(false)] / E > m_refineCurvature;
  const bool refineAlpha = alphaDx > m_refineAlpha;

  return refineCurv || refineAlpha;
}

#include <CD_NamespaceFooter.H>
