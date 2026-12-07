/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MeasureImplem.H
 * @brief  Implementation of CD_Measure.H
 * @author Robert Marskar
 */

#ifndef CD_MEASUREIMPLEM_H
#define CD_MEASUREIMPLEM_H

// Our includes
#include <CD_Measure.H>
#include <CD_Units.H>
#include <CD_NamespaceHeader.H>

inline const char*
Measure::coordinateSystem() noexcept
{
  return Measure::axisymmetric ? "axisymmetric" : "cartesian";
}

inline Real
Measure::radius(const IntVect& a_cell, const RealVect& a_dx, const RealVect& a_probLo) noexcept
{
  return a_probLo[0] + (static_cast<Real>(a_cell[0]) + 0.5) * a_dx[0];
}

inline Real
Measure::cellVolume(const IntVect& a_cell, const RealVect& a_dx, const RealVect& a_probLo) noexcept
{
#ifdef CD_RZ
  return 2.0 * Units::pi * Measure::radius(a_cell, a_dx, a_probLo) * a_dx[0] * a_dx[1];
#else
  static_cast<void>(a_cell);
  static_cast<void>(a_probLo);

  return a_dx.product();
#endif
}

inline Real
Measure::faceArea(const IntVect&       a_cell,
                  const int            a_dir,
                  const Side::LoHiSide a_side,
                  const RealVect&      a_dx,
                  const RealVect&      a_probLo) noexcept
{
#ifdef CD_RZ
  const Real rc = Measure::radius(a_cell, a_dx, a_probLo);

  if (a_dir == 0) {
    const Real rf = rc + ((a_side == Side::Lo) ? -0.5 : 0.5) * a_dx[0];

    return 2.0 * Units::pi * rf * a_dx[1];
  }

  return 2.0 * Units::pi * rc * a_dx[0];
#else
  static_cast<void>(a_cell);
  static_cast<void>(a_side);
  static_cast<void>(a_probLo);

  return a_dx.product() / a_dx[a_dir];
#endif
}

inline Real
Measure::faceWeight(const IntVect&       a_cell,
                    const int            a_dir,
                    const Side::LoHiSide a_side,
                    const RealVect&      a_dx,
                    const RealVect&      a_probLo) noexcept
{
#ifdef CD_RZ
  if (a_dir == 0) {
    const Real rc = Measure::radius(a_cell, a_dx, a_probLo);
    const Real rf = rc + ((a_side == Side::Lo) ? -0.5 : 0.5) * a_dx[0];

    return rf / rc;
  }

  return 1.0;
#else
  static_cast<void>(a_cell);
  static_cast<void>(a_dir);
  static_cast<void>(a_side);
  static_cast<void>(a_dx);
  static_cast<void>(a_probLo);

  return 1.0;
#endif
}

inline Real
Measure::cellVolume(const RealVect& a_cellCenter, const RealVect& a_dx) noexcept
{
#ifdef CD_RZ
  return 2.0 * Units::pi * a_cellCenter[0] * a_dx[0] * a_dx[1];
#else
  static_cast<void>(a_cellCenter);

  return a_dx.product();
#endif
}

inline Real
Measure::faceArea(const RealVect&      a_cellCenter,
                  const int            a_dir,
                  const Side::LoHiSide a_side,
                  const RealVect&      a_dx) noexcept
{
#ifdef CD_RZ
  if (a_dir == 0) {
    const Real rf = a_cellCenter[0] + ((a_side == Side::Lo) ? -0.5 : 0.5) * a_dx[0];

    return 2.0 * Units::pi * rf * a_dx[1];
  }

  return 2.0 * Units::pi * a_cellCenter[0] * a_dx[0];
#else
  static_cast<void>(a_cellCenter);
  static_cast<void>(a_side);

  return a_dx.product() / a_dx[a_dir];
#endif
}

inline Real
Measure::ebArea(const Real a_bndryArea, const RealVect& a_cellCenter, const RealVect& a_dx) noexcept
{
#ifdef CD_RZ
  return a_bndryArea * 2.0 * Units::pi * a_cellCenter[0] * a_dx[1];
#else
  static_cast<void>(a_cellCenter);

  return a_bndryArea * D_TERM(1.0, *a_dx[1], *a_dx[2]);
#endif
}

inline Real
Measure::radiusRatio(const IntVect&  a_fine,
                     const IntVect&  a_coarse,
                     const int       a_refRat,
                     const RealVect& a_dxCoar,
                     const RealVect& a_probLo) noexcept
{
#ifdef CD_RZ
  const Real rc = a_probLo[0] + (static_cast<Real>(a_coarse[0]) + 0.5) * a_dxCoar[0];
  const Real rf = a_probLo[0] + (static_cast<Real>(a_fine[0]) + 0.5) * a_dxCoar[0] / static_cast<Real>(a_refRat);

  return rf / rc;
#else
  static_cast<void>(a_fine);
  static_cast<void>(a_coarse);
  static_cast<void>(a_refRat);
  static_cast<void>(a_dxCoar);
  static_cast<void>(a_probLo);

  return 1.0;
#endif
}

inline Real
Measure::ebArea(const Real a_bndryArea, const IntVect& a_cell, const RealVect& a_dx, const RealVect& a_probLo) noexcept
{
#ifdef CD_RZ
  return a_bndryArea * 2.0 * Units::pi * Measure::radius(a_cell, a_dx, a_probLo) * a_dx[1];
#else
  static_cast<void>(a_cell);
  static_cast<void>(a_probLo);

  return a_bndryArea * D_TERM(1.0, *a_dx[1], *a_dx[2]);
#endif
}

#include <CD_NamespaceFooter.H>

#endif
