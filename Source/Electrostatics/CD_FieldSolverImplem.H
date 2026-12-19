/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_FieldSolverImplem.H
 * @brief  Implementation of CD_FieldSolver.H
 * @author Robert Marskar
 */

#ifndef CD_FIELDSOLVERIMPLEM_H
#define CD_FIELDSOLVERIMPLEM_H

// Our includes
#include <CD_FieldSolver.H>
#include <CD_NamespaceHeader.H>

Real
FieldSolver::getDielectricPermittivity(const RealVect& a_pos) const
{
  const Vector<Dielectric>& dielectrics = m_computationalGeometry->getDielectrics();

  Real relPerm = 0.0;

  if (m_multifluidIndexSpace->numPhases() > 1 && dielectrics.size() > 0) {

    // A dielectric's implicit function is positive inside it. The dielectrics that contain a_pos decide its
    // permittivity, and among those the one whose surface is closest. Only a position outside every dielectric takes
    // the dielectric whose surface is closest.
    Real minDist      = std::numeric_limits<Real>::infinity();
    Real minDistInner = std::numeric_limits<Real>::infinity();
    int  closest      = 0;
    int  closestInner = -1;

    for (int i = 0; i < dielectrics.size(); i++) {
      const RefCountedPtr<BaseIF> func = dielectrics[i].getImplicitFunction();

      const Real curDist = func->value(a_pos);

      if (std::abs(curDist) <= std::abs(minDist)) {
        minDist = curDist;
        closest = i;
      }

      if (curDist > 0.0 && curDist <= minDistInner) {
        minDistInner = curDist;
        closestInner = i;
      }
    }

    if (closestInner >= 0) {
      closest = closestInner;
    }

    relPerm = dielectrics[closest].getPermittivity(a_pos);
  }

  CH_assert(dielectrics.size() > 0);
  CH_assert(relPerm > 0.0);

  return relPerm;
}

template <class T>
T
FieldSolver::option(const std::string& a_key) const
{
  CH_assert(m_optionsTable != nullptr);

  return m_optionsTable->value<T>(m_caseBlock, a_key);
}

#include <CD_NamespaceFooter.H>

#endif
