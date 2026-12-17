/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBGeometryIF.cpp
 * @brief  Implementation of CD_EBGeometryIF.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>
#include <MayDay.H>

// Our includes
#include <CD_EBGeometryIF.H>
#include <CD_NamespaceHeader.H>

EBGeometryIF::EBGeometryIF(const std::shared_ptr<EBGeometry::Pool>& a_pool,
                           const EBGeometry::Expr<Real>&            a_expression,
                           const bool                               a_flipInside,
                           const Real                               a_zCoord)
  : m_pool(a_pool),
    m_tape(*a_pool, a_expression),
    m_region(WholeObject),
    m_subdomain(EBGeometry::Subdomains::None),
    m_flipInside(a_flipInside),
    m_zCoord(a_zCoord)
{
  CH_TIME("EBGeometryIF::EBGeometryIF(Expr)");
}

EBGeometryIF::EBGeometryIF(const std::shared_ptr<EBGeometry::Pool>& a_pool,
                           const Tape&                              a_tape,
                           const uint32_t                           a_region,
                           const bool                               a_flipInside,
                           const Real                               a_zCoord)
  : m_pool(a_pool),
    m_tape(a_tape),
    m_region(a_region),
    m_subdomain(EBGeometry::Subdomains::None),
    m_flipInside(a_flipInside),
    m_zCoord(a_zCoord)
{
  CH_TIME("EBGeometryIF::EBGeometryIF(Tape)");

  if (!m_pool || !m_tape.isAttachedTo(*m_pool)) {
    MayDay::Abort("EBGeometryIF::EBGeometryIF(Tape) - the pool does not hold the tape");
  }

  if (m_region != WholeObject && m_region >= m_tape.getNumRegions()) {
    MayDay::Abort("EBGeometryIF::EBGeometryIF(Tape) - the region is not one of the tape's regions");
  }
}

EBGeometryIF::EBGeometryIF(const std::shared_ptr<EBGeometry::Pool>& a_pool,
                           const Tape&                              a_tape,
                           const EBGeometry::Subdomains&            a_subdomains,
                           const uint32_t                           a_subdomain,
                           const bool                               a_flipInside,
                           const Real                               a_zCoord)
  : m_pool(a_pool),
    m_tape(a_tape),
    m_region(WholeObject),
    m_subdomains(a_subdomains),
    m_subdomain(a_subdomain),
    m_flipInside(a_flipInside),
    m_zCoord(a_zCoord)
{
  CH_TIME("EBGeometryIF::EBGeometryIF(Subdomains)");

  if (m_subdomain >= m_subdomains.getNumSubdomains()) {
    MayDay::Abort("EBGeometryIF::EBGeometryIF(Subdomains) - the subdomain is not one of the table's");
  }
}

EBGeometryIF::EBGeometryIF(const EBGeometryIF& a_inputIF)
  : m_pool(a_inputIF.m_pool),
    m_tape(a_inputIF.m_tape),
    m_region(a_inputIF.m_region),
    m_subdomains(a_inputIF.m_subdomains),
    m_subdomain(a_inputIF.m_subdomain),
    m_flipInside(a_inputIF.m_flipInside),
    m_zCoord(a_inputIF.m_zCoord)
{}

EBGeometryIF::~EBGeometryIF()
{}

Real
EBGeometryIF::value(const RealVect& a_point) const
{
#if CH_SPACEDIM == 2
  const EBGeometry::Vec3T<Real> p(a_point[0], a_point[1], m_zCoord);
#else
  const EBGeometry::Vec3T<Real> p(a_point[0], a_point[1], a_point[2]);
#endif

  Real ret;

  if (m_subdomain != EBGeometry::Subdomains::None) {
    ret = m_tape.signedDistance(p, m_subdomains, m_subdomain);
  }
  else if (m_region != WholeObject) {
    ret = m_tape.signedDistance(p, m_region);
  }
  else {
    ret = m_tape.signedDistance(p);
  }

  return m_flipInside ? -ret : ret;
}

BaseIF*
EBGeometryIF::newImplicitFunction() const
{
  return static_cast<BaseIF*>(new EBGeometryIF(*this));
}

#include <CD_NamespaceFooter.H>
