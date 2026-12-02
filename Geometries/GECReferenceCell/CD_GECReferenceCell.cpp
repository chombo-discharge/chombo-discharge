/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_GECReferenceCell.cpp
 * @brief  Implementation of CD_GECReferenceCell.H
 * @author Robert Marskar
 */

// Std includes
#include <vector>

// Chombo includes
#include <ParmParse.H>

// Our includes
#include <CD_EBGeometryIF.H>
#include <CD_GECReferenceCell.H>
#include <CD_NamespaceHeader.H>

/// @cond DOXYGEN_SKIP
using Vec3 = EBGeometry::Vec3T<Real>;
using Expr = EBGeometry::Expr<Real>;
/// @endcond

GECReferenceCell::GECReferenceCell()
{
  using namespace EBGeometry;

  const Real H   = 0.1016;
  const Real g   = 0.0254;
  const Real r1  = 0.0508;
  const Real r2  = 0.0523;
  const Real r3  = 0.0538;
  const Real r4  = 0.1016;
  const Real c   = (r2 - r1) / 2.0;
  const Real eps = 2.1;

  Real vesselCurvature = 0.0;
  Real wallSmooth      = 0.0;

  ParmParse pp("GECReferenceCell");

  pp.get("vessel_curvature", vesselCurvature);
  pp.get("wall_smooth", wallSmooth);

  if (vesselCurvature <= 0.0 || vesselCurvature >= r4 || 2.0 * vesselCurvature >= H) {
    MayDay::Error("GECReferenceCell::GECReferenceCell - 'vessel_curvature' must be > 0, less than the vessel radius, "
                  "and less than half of the vessel height");
  }
  if (wallSmooth < 0.0) {
    MayDay::Error("GECReferenceCell::GECReferenceCell - 'wall_smooth' must be >= 0");
  }

  // Construct the lower (non-powered) electrode parts.
  const Vec3 zero = Vec3::zeros();
  const Vec3 yhat = Vec3::unit(1);

  // Lower electrode and insulator objects. The torus ring lies in the xz-plane, around the y-axis.
  const Expr innerElectrodeLo = Translate(RoundedCylinderSDF<Real>(zero, r1, c, 1.0), -0.5 * yhat - 0.5 * g * yhat);
  const Expr insulatorLo      = CylinderSDF<Real>(-yhat, -0.5 * g * yhat, 0.5 * (r2 + r3));
  const Expr outerElectrodeLo = Translate(Elongate(TorusSDF<Real>(zero, r3 - c, c), 0.5 * yhat),
                                          -0.5 * yhat - 0.5 * (g + 2 * c) * yhat);

  // Upper objects -- simple reflections of the lower objects.
  const Expr innerElectrodeHi = Reflect(innerElectrodeLo, 1);
  const Expr insulatorHi      = Reflect(insulatorLo, 1);
  const Expr outerElectrodeHi = Reflect(outerElectrodeLo, 1);

  // Cylindrical vessel -- subtract all the other parts. Where the electrodes pass through the wall, the corner between
  // the wall and the electrode is filled with a fillet of about wall_smooth in radius: the wall is smoothly unioned
  // with each electrode on its own, so that no two electrodes blend into each other, and the electrodes are then cut
  // out again with a sharp edge so that the vessel never overlaps them. The insulators meet the wall with a sharp edge.
  const Expr wall = Complement(RoundedCylinderSDF<Real>(zero, r4, vesselCurvature, H));

  const std::vector<Expr> electrodes = {innerElectrodeLo, outerElectrodeLo, innerElectrodeHi, outerElectrodeHi};
  const std::vector<Expr> parts =
    {innerElectrodeLo, outerElectrodeLo, insulatorLo, innerElectrodeHi, outerElectrodeHi, insulatorHi};

  Expr filleted = wall;

  if (wallSmooth > 0.0) {
    std::vector<Expr> filletedWalls;

    for (const Expr& electrode : electrodes) {
      filletedWalls.push_back(SmoothUnion(wall, electrode, wallSmooth));
    }

    filleted = Union(filletedWalls);
  }

  const Expr vessel = Difference(filleted, parts);

  // Create electrodes and dielectrics with associated BCs for chombo-discharge
  const auto implicitFunction = [this](const Expr& a_expr) -> RefCountedPtr<BaseIF> {
    return RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, a_expr, true, 0.0));
  };

  m_electrodes.push_back(Electrode(implicitFunction(innerElectrodeLo), true));
  m_dielectrics.push_back(Dielectric(implicitFunction(insulatorLo), eps));
  m_electrodes.push_back(Electrode(implicitFunction(outerElectrodeLo), false));

  m_electrodes.push_back(Electrode(implicitFunction(innerElectrodeHi), false));
  m_dielectrics.push_back(Dielectric(implicitFunction(insulatorHi), eps));
  m_electrodes.push_back(Electrode(implicitFunction(outerElectrodeHi), false));

  m_electrodes.push_back(Electrode(implicitFunction(vessel), false));
}

GECReferenceCell::~GECReferenceCell()
{}

#include <CD_NamespaceFooter.H>
