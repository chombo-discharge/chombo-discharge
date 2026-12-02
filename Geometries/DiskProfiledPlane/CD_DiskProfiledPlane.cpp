/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @brief CD_DiskProfiledPlane.cpp
 * @brief Implementation of CD_DiskProfiledPlane.H
 * @author Robert Marskar
 */

// Std includes
#include <string>
#include <iostream>
#include <limits>
#include <optional>

// Chombo includes
#include <CH_Timer.H>
#include <ParmParse.H>

// Our includes
#include <CD_EBGeometryIF.H>
#include <CD_RoundedCylinderIF.H>
#include <CD_DiskProfiledPlane.H>
#include <CD_NamespaceHeader.H>

using namespace EBGeometry;

/// @cond DOXYGEN_SKIP
using Vec3 = EBGeometry::Vec3T<Real>;
using Expr = EBGeometry::Expr<Real>;
/// @endcond

DiskProfiledPlane::DiskProfiledPlane() noexcept
{
  CH_TIME("DiskProfiledPlane::DiskProfiledPlane");

  bool useElectrode  = false;
  bool useDielectric = false;

  ParmParse pp("DiskProfiledPlane");

  pp.get("use_electrode", useElectrode);
  pp.get("use_dielectric", useDielectric);

  m_electrodes.resize(0);
  m_dielectrics.resize(0);

  if (useElectrode) {
    this->defineElectrode();
  }
  if (useDielectric) {
    this->defineDielectric();
  }
}

void
DiskProfiledPlane::defineElectrode() noexcept
{
  CH_TIME("DiskProfiledPlane::defineElectrode");

  bool isLive         = false;
  Real wheelThickness = 0.0;
  Real wheelRadius    = 0.0;
  Real wheelCurvature = 0.0;
  Real stemRadius     = 0.0;
  Real wheelSmooth    = 0.0;

  Vector<Real> v(3, 0.0);

  ParmParse pp("DiskProfiledPlane");

  // Get input parameters
  pp.get("wheel_live", isLive);
  pp.get("wheel_extra_thickness", wheelThickness);
  pp.get("wheel_radius", wheelRadius);
  pp.get("wheel_curvature", wheelCurvature);
  pp.get("wheel_stem_radius", stemRadius);
  pp.get("wheel_smooth", wheelSmooth);
  pp.getarr("wheel_center", v, 0, SpaceDim);

  // Create disk electrode using EBGeometry. This is an elongation of the union of a torus and a cylinder. Created
  // in the xy-plane and then put into place later.

  // The torus ring lies in the xz-plane; turning it by 90 degrees about x puts it in the xy-plane.
  const Expr torus    = Rotate(TorusSDF<Real>(Vec3::zeros(), wheelRadius, wheelCurvature), 90.0, 0);
  const Expr cylinder = CylinderSDF<Real>(Vec3::unit(2) * wheelCurvature, -Vec3::unit(2) * wheelCurvature, wheelRadius);

  // Make smooth union and put into place.
  Expr wheel = Union(torus, cylinder);
  if (stemRadius > 0.0) {
    const Expr holder = CapsuleSDF<Real>(Vec3::zeros(), 1.E10 * Vec3::unit(1), stemRadius);

    wheel = (wheelSmooth > 0.0) ? SmoothUnion(wheel, holder, wheelSmooth) : Union(wheel, holder);
  }
  if (wheelThickness > 0.0) {
    wheel = Elongate(wheel, 0.5 * wheelThickness * Vec3::unit(2));
  }
  wheel = Rotate(wheel, 90.0, 1);
  wheel = Translate(wheel, Vec3(v[0], v[1], v[2]));

  if (SpaceDim == 2) {
    wheel = Elongate(wheel, std::numeric_limits<Real>::max() * Vec3::unit(2));
  }

  // Turn EBGeometry into Chombo
  m_electrodes.push_back(Electrode(RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, wheel, true, 0.0)), isLive));
}

void
DiskProfiledPlane::defineDielectric() noexcept
{
  CH_TIME("DiskProfiledPlane::defineDielectric");

  std::string str;

  Real boxCurvature   = 0.0;
  Real permittivity   = 1.0;
  Real sphereRadius   = 0.0;
  Real cylinderRadius = 0.0;

  Vector<Real> boxDimensions(3, std::numeric_limits<Real>::max());
  Vector<Real> boxTranslation(3, 0.0);
  Vector<Real> profileTranslate(3, 0.0);
  Vector<Real> profileRepetitionLo(3, 0.0);
  Vector<Real> profileRepetitionHi(3, 0.0);
  Vector<Real> profilePeriod(3, 0.0);
  Vector<Real> squareDimensions(3, std::numeric_limits<Real>::max());

  // Get input parameters.
  ParmParse pp("DiskProfiledPlane");

  pp.get("profile_type", str);
  pp.get("box_permittivity", permittivity);
  pp.get("box_curvature", boxCurvature);
  pp.get("sphere_radius", sphereRadius);
  pp.get("cylinder_radius", cylinderRadius);

  pp.getarr("box_dimensions", boxDimensions, 0, 3);
  pp.getarr("box_translate", boxTranslation, 0, 3);
  pp.getarr("profile_translate", profileTranslate, 0, 3);
  pp.getarr("profile_repetition_lo", profileRepetitionLo, 0, 3);
  pp.getarr("profile_repetition_hi", profileRepetitionHi, 0, 3);
  pp.getarr("profile_period", profilePeriod, 0, 3);
  pp.getarr("square_dimensions", squareDimensions, 0, 3);

  if (boxCurvature <= 0.0) {
    MayDay::Error("DiskProfiledPlane::defineDielectric - must have 'box_curvature' > 0.0");
  }

  const Vec3 boxDims(boxDimensions[0], boxDimensions[1], boxDimensions[2]);
  const Vec3 profileTra(profileTranslate[0], profileTranslate[1], profileTranslate[2]);
  const Vec3 profileRepLo(profileRepetitionLo[0], profileRepetitionLo[1], profileRepetitionLo[2]);
  const Vec3 profileRepHi(profileRepetitionHi[0], profileRepetitionHi[1], profileRepetitionHi[2]);
  const Vec3 profilePer(profilePeriod[0], profilePeriod[1], profilePeriod[2]);
  const Vec3 squareDim(squareDimensions[0], squareDimensions[1], squareDimensions[2]);

  // Basic rounded box.
  // Basic rounded box, with its outer side lengths given.
  Expr roundedBox = Translate(RoundedBoxSDF<Real>(Vec3::zeros(), boxDims, boxCurvature),
                              -0.5 * boxDimensions[1] * Vec3::unit(1));

  // Determine the requested profile type.
  const Real          inf = std::numeric_limits<Real>::max();
  std::optional<Expr> profile;
  if (str == "square") {
    profile.emplace(RoundedBoxSDF<Real>(Vec3::zeros(), squareDim, boxCurvature));
  }
  else if (str == "sphere") {
    profile.emplace(SphereSDF<Real>(Vec3::zeros(), sphereRadius));
  }
  else if (str == "cylinder_x") {
    profile.emplace(Elongate(SphereSDF<Real>(Vec3::zeros(), cylinderRadius), inf * Vec3::unit(0)));
  }
  else if (str == "cylinder_y") {
    profile.emplace(Elongate(SphereSDF<Real>(Vec3::zeros(), cylinderRadius), inf * Vec3::unit(1)));
  }
  else if (str == "cylinder_z") {
    profile.emplace(Elongate(SphereSDF<Real>(Vec3::zeros(), cylinderRadius), inf * Vec3::unit(2)));
  }
  else if (str == "none") {
  }
  else {
    MayDay::Abort("DiskProfiledPlane::defineDielectric - unsupported profile type requested");
  }

  // Translate and repeat the profiles. Then do a smooth difference.
  if (profile) {
    const Expr profiles = FiniteRepetition(Translate(*profile, profileTra), profilePer, profileRepLo, profileRepHi);

    roundedBox = SmoothDifference(roundedBox, profiles, boxCurvature);
  }

  // Translate box into place.
  roundedBox = Translate(roundedBox, Vec3(boxTranslation[0], boxTranslation[1], boxTranslation[2]));

  if (SpaceDim == 2) {
    roundedBox = Elongate(roundedBox, std::numeric_limits<Real>::max() * Vec3::unit(2));
  }

  // Finally, create our dielectric.
  m_dielectrics.push_back(
    Dielectric(RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, roundedBox, true, 0.0)), permittivity));
}

#include <CD_NamespaceFooter.H>
