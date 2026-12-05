/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_LocationImplem.H
 * @brief  Implementation of CD_Location.H
 * @author Robert Marskar
 */

#ifndef CD_LOCATIONIMPLEM_H
#define CD_LOCATIONIMPLEM_H

// Our includes
#include <CD_Location.H>
#include <CD_NamespaceHeader.H>

inline RealVect
Location::position(const Location::Cell a_position,
                   const VolIndex&      a_vof,
                   const EBISBox&       a_ebisbox,
                   const RealVect&      a_dx)
{

  RealVect ret;

  switch (a_position) {
  case Location::Cell::Center: {
    ret = RealVect(a_vof.gridIndex()) + 0.5 * RealVect::Unit;

    break;
  }
  case Location::Cell::Centroid: {
    ret = RealVect(a_vof.gridIndex()) + 0.5 * RealVect::Unit + a_ebisbox.centroid(a_vof);

    break;
  }
  case Location::Cell::Boundary: {
    ret = RealVect(a_vof.gridIndex()) + 0.5 * RealVect::Unit + a_ebisbox.bndryCentroid(a_vof);

    break;
  }
  default: {
    MayDay::Error("LeastSquares::position -- bad location input.");

    break;
  }
  }

  ret *= a_dx;

  return ret;
}

inline RealVect
Location::position(const Location::Face a_position,
                   const FaceIndex&     a_face,
                   const EBISBox&       a_ebisbox,
                   const RealVect&      a_dx)
{
  RealVect      ret;
  const IntVect iv = a_face.gridIndex(Side::Hi);

  switch (a_position) {
  case Location::Face::Center: {
    ret = (RealVect(iv) + 0.5 * RealVect::Unit) - 0.5 * BASISREALV(a_face.direction());

    break;
  }
  case Location::Face::Centroid: {
    ret = (RealVect(iv) + 0.5 * RealVect::Unit) - 0.5 * BASISREALV(a_face.direction());

    const RealVect faceCentroid = a_ebisbox.centroid(a_face);

    for (int dir = 0; dir < SpaceDim; dir++) { // Direction a_face is undefined.
      if (dir != a_face.direction()) {
        ret[dir] += faceCentroid[dir];
      }
    }

    break;
  }
  default: {
    MayDay::Error("LeastSquares::position - bad location input.");

    break;
  }
  }

  ret *= a_dx;

  return ret;
}

inline RealVect
Location::unitCellNormal(const RealVect& a_normal, const RealVect& a_dx) noexcept
{
  const RealVect scale = a_dx / a_dx[0];

  RealVect normal = a_normal;

  if (scale != RealVect::Unit) {
    normal *= scale;

    const Real length = normal.vectorLength();

    if (length > 0.0) {
      normal /= length;
    }
  }

  return normal;
}

#include <CD_NamespaceFooter.H>

#endif
