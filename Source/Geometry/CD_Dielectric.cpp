/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Dielectric.cpp
 * @brief  Implementation of CD_Dielectric.H
 * @author Robert marskar
 * @date   Nov. 2017
 */

// Our includes
#include <CD_Dielectric.H>
#include <CD_NamespaceHeader.H>

Dielectric::Dielectric() : m_isDefined(false)
{
  CH_TIME("Dielectric::Dielectric()");
}

Dielectric::Dielectric(const RefCountedPtr<BaseIF>& a_baseIF, const Real a_permittivity) : Dielectric()
{
  CH_TIME("Dielectric::Dielectric(RefCountedPtr<BaseIF>, Real)");

  CH_assert(!a_baseIF.isNull());

  this->define(a_baseIF, a_permittivity);
}

Dielectric::Dielectric(const RefCountedPtr<BaseIF>&                     a_baseIF,
                       const std::function<Real(const RealVect a_pos)>& a_permittivity)
  : Dielectric()
{
  CH_TIME("Dielectric::Dielectric(RefCountedPtr<BaseIF>, std::function<Real(const RealVect a_pos)>)");

  CH_assert(!a_baseIF.isNull());

  this->define(a_baseIF, a_permittivity);
}

Dielectric::~Dielectric() = default;

void
Dielectric::define(const RefCountedPtr<BaseIF>& a_baseIF, const Real a_permittivity)
{
  CH_TIME("Dielectric::define(RefCountedPtr<BaseIF>, Real)");

  CH_assert(!a_baseIF.isNull());

  m_baseIF               = a_baseIF;
  m_constantPermittivity = a_permittivity;
  m_useConstant          = true;
  m_isDefined            = true;
}

void
Dielectric::define(const RefCountedPtr<BaseIF>&                     a_baseIF,
                   const std::function<Real(const RealVect a_pos)>& a_permittivity)
{
  CH_TIME("Dielectric::define(RefCountedPtr<BaseIF>, std::function<Real(const RealVect a_pos)>)");

  CH_assert(!a_baseIF.isNull());

  m_baseIF               = a_baseIF;
  m_variablePermittivity = a_permittivity;
  m_useConstant          = false;
  m_isDefined            = true;
}

const RefCountedPtr<BaseIF>&
Dielectric::getImplicitFunction() const
{
  CH_assert(m_isDefined);

  return (m_baseIF);
}

Real
Dielectric::getPermittivity(const RealVect& a_pos) const
{
  CH_assert(m_isDefined);

  Real ret = 1.0;

  if (m_useConstant) {
    ret = m_constantPermittivity;
  }
  else {
    ret = m_variablePermittivity(a_pos);
  }

  return ret;
}

void
Dielectric::setMaterial(const std::string& a_material)
{
  CH_TIME("Dielectric::setMaterial");

  m_material = a_material;
}

const std::string&
Dielectric::getMaterial() const
{
  CH_TIME("Dielectric::getMaterial");

  return m_material;
}

#include <CD_NamespaceFooter.H>
