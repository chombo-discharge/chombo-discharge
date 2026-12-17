/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Electrode.cpp
 * @brief  Implementation of CD_Electrode.H
 * @author Robert marskar
 */

// Our includes
#include <CD_Electrode.H>
#include <CD_NamespaceHeader.H>

Electrode::Electrode()
{
  CH_TIME("Electrode::Electrode()");
}

Electrode::Electrode(const RefCountedPtr<BaseIF>& a_baseIF, const bool a_live, const Real a_voltageFraction)
  : Electrode()
{
  CH_TIME("Electrode::Electrode(RefCountedPtr<BaseIF>, bool, Real");

  CH_assert(!a_baseIF.isNull());

  this->define(a_baseIF, a_live, a_voltageFraction);
}

Electrode::~Electrode() = default;

void
Electrode::define(const RefCountedPtr<BaseIF>& a_baseIF, const bool a_live, const Real a_voltageFraction)
{
  CH_TIME("Electrode::define(RefCountedPtr<BaseIF>, bool, Real");

  CH_assert(!a_baseIF.isNull());

  m_baseIF          = a_baseIF;
  m_isLive          = a_live;
  m_voltageFraction = a_voltageFraction;
  m_isDefined       = true;
}

const RefCountedPtr<BaseIF>&
Electrode::getImplicitFunction() const
{
  CH_assert(m_isDefined);

  return (m_baseIF);
}

const bool&
Electrode::isLive() const
{
  CH_TIME("Electrode::isLive()");

  CH_assert(m_isDefined);

  return (m_isLive);
}

const Real&
Electrode::getFraction() const
{
  CH_TIME("Electrode::getFraction()");

  CH_assert(m_isDefined);

  return (m_voltageFraction);
}

void
Electrode::setMaterial(const std::string& a_material)
{
  CH_TIME("Electrode::setMaterial");

  m_material = a_material;
}

const std::string&
Electrode::getMaterial() const
{
  CH_TIME("Electrode::getMaterial");

  return m_material;
}

#include <CD_NamespaceFooter.H>
