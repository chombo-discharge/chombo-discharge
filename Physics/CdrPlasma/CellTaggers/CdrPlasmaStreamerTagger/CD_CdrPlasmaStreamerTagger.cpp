/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrPlasmaStreamerTagger.cpp
 * @brief  Implementation of CD_CdrPlasmaStreamerTagger.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_CdrPlasmaStreamerTagger.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::CdrPlasma;

CdrPlasmaStreamerTagger::~CdrPlasmaStreamerTagger()
{
  CH_TIME("CdrPlasmaStreamerTagger::~CdrPlasmaStreamerTagger()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStreamerTagger::~CdrPlasmaStreamerTagger()" << endl;
  }
}

CdrPlasmaStreamerTagger::CdrPlasmaStreamerTagger(const RefCountedPtr<CdrPlasmaPhysics>&      a_physics,
                                                 const RefCountedPtr<CdrPlasmaStepper>&      a_timeStepper,
                                                 const RefCountedPtr<AmrMesh>&               a_amr,
                                                 const RefCountedPtr<ComputationalGeometry>& a_computationalGeometry)
{
  CH_TIME("CdrPlasmaStreamerTagger::CdrPlasmaStreamerTagger(RefCountedPtr<...>x4)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStreamerTagger::CdrPlasmaStreamerTagger(RefCountedPtr<...>x4)" << endl;
  }

  // Call parent define function for setting the input parameters.
  this->define(a_physics, a_timeStepper, a_amr, a_computationalGeometry);

  m_name       = "CdrPlasmaStreamerTagger";
  m_numTracers = 2; // 2 tracer fields -- the electric field and the Townsend ionization coefficient.
}

const Options&
CdrPlasmaStreamerTagger::options()
{
  static const Options table = CellTagger::baseOptions(
                                 "CdrPlasmaStreamerTagger",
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
CdrPlasmaStreamerTagger::parseOptions()
{
  CH_TIME("CdrPlasmaStreamerTagger::parseOptions()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStreamerTagger::parseOptions()" << endl;
  }

  this->readCaseBlock(CdrPlasmaStreamerTagger::options(), "CdrPlasmaStreamerTagger");
  this->parseVerbosity();
  this->parseTagBoxes();
  this->parseRefinementBoxes();
  this->parseBuffer();

  // Parse class options.
  m_coarCurv        = this->option<Real>("coarsen_curvature");
  m_refiCurv        = this->option<Real>("refine_curvature");
  m_refiAlpha       = this->option<Real>("refine_alpha");
  m_coarAlpha       = this->option<Real>("coarsen_alpha");
  m_maxCoarsenLevel = this->option<int>("min_coarsen_level");
}

void
CdrPlasmaStreamerTagger::parseRuntimeOptions()
{
  CH_TIME("CdrPlasmaStreamerTagger::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStreamerTagger::parseRuntimeOptions()" << endl;
  }
  this->parseOptions();
}

Vector<Real>
CdrPlasmaStreamerTagger::tracer(const RealVect& a_pos,
                                const Real /*a_time*/,
                                const RealVect& /*a_dx*/,
                                const RealVect& a_electricField,
                                const Real /*a_minElectricField*/,
                                const Real a_maxElectricField,
                                const RealVect& /*a_gradElectricField*/,
                                const Real /*a_minGradElectricField*/,
                                const Real /*a_maxGradElectricField*/) const
{
  Vector<Real> tracers(m_numTracers, 0.0);

  // We define the two tracer fields as the electric strength |E| and as the alpha-coefficient.

  const Real E = a_electricField.vectorLength();

  // Set tracer fields
  tracers[0] = E / a_maxElectricField;
  tracers[1] = m_physics->computeAlpha(E, a_pos);
  tracers[1] -= m_physics->computeEta(E, a_pos);

  return tracers;
}

bool
CdrPlasmaStreamerTagger::coarsenCell(const RealVect& /*a_pos*/,
                                     const Real /*a_time*/,
                                     const RealVect&         a_dx,
                                     const int               a_lvl,
                                     const Vector<Real>&     a_tracers,
                                     const Vector<RealVect>& a_gradTracers) const
{
  bool coarsen = false;

  // TLDR: Coarsen if both criteria are met.

  if (a_lvl >= m_maxCoarsenLevel) {
    const bool curvCriterion = (a_tracers[0] > 0.0)
                                 ? (a_gradTracers[0].vectorLength() * a_dx[a_dx.maxDir(false)] / a_tracers[0] <
                                    m_coarCurv)
                                 : true;
    coarsen                  = curvCriterion && a_tracers[1] * a_dx[a_dx.maxDir(false)] < m_coarAlpha;
  }
  else {
    coarsen = false;
  }

  return coarsen;
}

bool
CdrPlasmaStreamerTagger::refineCell(const RealVect& /*a_pos*/,
                                    const Real /*a_time*/,
                                    const RealVect& a_dx,
                                    const int /*a_lvl*/,
                                    const Vector<Real>&     a_tracers,
                                    const Vector<RealVect>& a_gradTracers) const
{
  // TLDR: Refine if either criterion are met.

  const bool refine1 = (a_tracers[0] > 0.0) &&
                       (a_gradTracers[0].vectorLength() * a_dx[a_dx.maxDir(false)] / a_tracers[0] > m_refiCurv);
  const bool refine2 = a_tracers[1] * a_dx[a_dx.maxDir(false)] > m_refiAlpha;

  return refine1 || refine2;
}

#include <CD_NamespaceFooter.H>
