/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MechanicalShaft.cpp
 * @brief  Implementation of CD_MechanicalShaft.H
 * @author Robert Marskar
 */

// Std includes
#include <string>
#include <iostream>
#include <fstream>
#include <optional>
#include <vector>

// Chombo includes
#include <ParmParse.H>
#include <BaseIF.H>
#include <SphereIF.H>

// Our includes
#include <CD_MechanicalShaft.H>
#include <CD_CylinderSdf.H>
#include <CD_EBGeometryIF.H>
#include <CD_RoundedCylinderIF.H>
#include <CD_NamespaceHeader.H>

/// @cond DOXYGEN_SKIP
using Vec3 = EBGeometry::Vec3T<Real>;
using Expr = EBGeometry::Expr<Real>;
/// @endcond

MechanicalShaft::MechanicalShaft() noexcept
{
  CH_TIME("MechanicalShaft::MechanicalShaft");

  m_electrodes.resize(0);
  m_dielectrics.resize(0);

  ParmParse pp("MechanicalShaft");

  Real eps0          = 1.0;
  bool useElectrode  = false;
  bool useDielectric = false;

  pp.get("eps0", eps0);
  pp.get("use_electrode", useElectrode);
  pp.get("use_dielectric", useDielectric);

  // Define shit.
  if (useElectrode) {
    this->defineElectrode();
  }
  if (useDielectric) {
    this->defineDielectric();
  }

  this->setGasPermittivity(eps0);
}

MechanicalShaft::~MechanicalShaft() noexcept
{
  CH_TIME("MechanicalShaft::~MechanicalShaft");
}

void
MechanicalShaft::defineElectrode() noexcept
{
  CH_TIME("MechanicalShaft::defineElectrode");

  ParmParse pp("MechanicalShaft");

  Vector<Real> v;
  std::string  orientation = "+z";
  Vec3         translate   = Vec3::zeros();

  bool live        = false;
  Real length      = -1.0;
  Real innerRadius = -1.0;
  Real outerRadius = -1.0;
  Real curvature   = -1.0;

  pp.get("electrode.live", live);
  pp.get("electrode.inner.radius", innerRadius);
  pp.get("electrode.outer.radius", outerRadius);
  pp.get("electrode.curvature", curvature);
  pp.get("electrode.length", length);
  pp.get("electrode.orientation", orientation);
  pp.getarr("electrode.translate", v, 0, SpaceDim);

  for (int dir = 0; dir < SpaceDim; dir++) {
    translate[dir] = v[dir];
  }

  CH_assert(length > 0.0);
  CH_assert(innerRadius > 0.0);
  CH_assert(outerRadius > 0.0);
  CH_assert(outerRadius > innerRadius);
  CH_assert(curvature > 0.0);

  const Vec3 zHi(0.0, 0.0, 0.5 * curvature);
  const Vec3 zLo(0.0, 0.0, -0.5 * curvature);

  const Real halfCurv = 0.5 * curvature;

  // The torus ring lies in the xz-plane; turning it by 90 degrees about x puts it in the xy-plane.
  const Expr outerCylinder = EBGeometry::CylinderSDF<Real>(zLo, zHi, outerRadius - halfCurv);
  const Expr innerCylinder = EBGeometry::CylinderSDF<Real>(zLo, zHi, innerRadius + halfCurv);
  const Expr outerTorus    = EBGeometry::Rotate(
    EBGeometry::TorusSDF<Real>(Vec3::zeros(), outerRadius - halfCurv, halfCurv),
    90.0,
    0);
  const Expr innerTorus = EBGeometry::Rotate(
    EBGeometry::TorusSDF<Real>(Vec3::zeros(), innerRadius + halfCurv, halfCurv),
    90.0,
    0);

  Expr hollowCylinder = EBGeometry::Union(
    EBGeometry::Union(EBGeometry::Difference(outerCylinder, innerCylinder), outerTorus),
    innerTorus);

  if (length - curvature > 0.0) {
    hollowCylinder = EBGeometry::Elongate(hollowCylinder, Vec3(0.0, 0.0, 0.5 * (length - curvature)));
  }

  // Rotate into place and translate
  if (orientation == "+x") {
    hollowCylinder = EBGeometry::Rotate(hollowCylinder, 90.0, 1);
  }
  else if (orientation == "-x") {
    hollowCylinder = EBGeometry::Rotate(hollowCylinder, -90.0, 1);
  }
  else if (orientation == "+y") {
    hollowCylinder = EBGeometry::Rotate(hollowCylinder, -90.0, 0);
  }
  else if (orientation == "-y") {
    hollowCylinder = EBGeometry::Rotate(hollowCylinder, 90.0, 0);
  }
  else if (orientation == "+z") {
    hollowCylinder = EBGeometry::Rotate(hollowCylinder, 180.0, 0);
  }
  else if (orientation == "-z") {
  }
  else {
    MayDay::Error("MechanicalShaft::defineElectrode - logic bust in orientation. Must be -x, +x, -y, ....");
  }

  // Translate to user-specified position.
  hollowCylinder = EBGeometry::Translate(hollowCylinder, translate);

  // Stretch along z-axis if this is a 2D geometry.
  if (SpaceDim == 2) {
    hollowCylinder = EBGeometry::Elongate(hollowCylinder, std::numeric_limits<Real>::max() * Vec3::unit(2));
  }

  // Turn into Chombo-speak.
  RefCountedPtr<BaseIF> elec = RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, hollowCylinder, true, 0.0));

  m_electrodes.resize(1);
  m_electrodes[0].define(elec, live);
}

void
MechanicalShaft::defineDielectric() noexcept
{
  CH_TIME("MechanicalShaft::defineDielectric");

  ParmParse pp("MechanicalShaft");

  std::string shape;
  std::string orientation = "+z";

  Real eps       = -1.0;
  Vec3 translate = Vec3::zeros();

  Vector<Real> v;

  pp.get("dielectric.shape", shape);
  pp.get("dielectric.permittivity", eps);
  pp.get("dielectric.orientation", orientation);
  pp.getarr("dielectric.translate", v, 0, SpaceDim);

  for (int dir = 0; dir < SpaceDim; dir++) {
    translate[dir] = v[dir];
  }

  std::optional<Expr> shapeExpr;

  if (shape == "cylinder") {
    shapeExpr.emplace(this->getSimpleCylinder());
  }
  else if (shape == "polygon") {
    shapeExpr.emplace(this->getPolygon());
  }
  else if (shape == "circular_profiles") {
    shapeExpr.emplace(this->getCircularProfiles());
  }
  else {
    MayDay::Abort("MechanicalShaft::defineDielectric - unknown argument 'dielectric.shape'");
  }

  CH_assert(eps >= 1.0);

  Expr shaft = *shapeExpr;

  // Rotate into place and translate
  if (orientation == "+x") {
    shaft = EBGeometry::Rotate(shaft, 90.0, 1);
  }
  else if (orientation == "-x") {
    shaft = EBGeometry::Rotate(shaft, -90.0, 1);
  }
  else if (orientation == "+y") {
    shaft = EBGeometry::Rotate(shaft, -90.0, 0);
  }
  else if (orientation == "-y") {
    shaft = EBGeometry::Rotate(shaft, 90.0, 0);
  }
  else if (orientation == "+z") {
    shaft = EBGeometry::Rotate(shaft, 180.0, 0);
  }
  else if (orientation == "-z") {
  }
  else {
    MayDay::Error("MechanicalShaft::defineElectrode - logic bust in orientation. Must be -x, +x, -y, ....");
  }

  // Translate to user-specified position.
  shaft = EBGeometry::Translate(shaft, translate);

  // Stretch along z-axis if this is a 2D geometry.
  if (SpaceDim == 2) {
    shaft = EBGeometry::Elongate(shaft, std::numeric_limits<Real>::max() * Vec3::unit(2));
  }

  RefCountedPtr<BaseIF> diel = RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, shaft, true, 0.0));

  m_dielectrics.resize(1);
  m_dielectrics[0].define(diel, eps);
}

EBGeometry::Expr<Real>
MechanicalShaft::getSimpleCylinder() const noexcept
{
  CH_TIME("MechanicalShaft::getSimpleCylinder");

  ParmParse pp("MechanicalShaft");

  Real radius = -1.0;

  pp.get("dielectric.cylinder.radius", radius);

  CH_assert(radius > 0.0);

  return EBGeometry::InfiniteCylinderSDF<Real>(Vec3::zeros(), radius, 2);
}

EBGeometry::Expr<Real>
MechanicalShaft::getPolygon() const noexcept
{
  ParmParse pp("MechanicalShaft");

  int  numSides = -1;
  Real radius   = -1.0;
  Real curv     = -1.0;

  pp.get("dielectric.polygon.num_sides", numSides);
  pp.get("dielectric.polygon.radius", radius);
  pp.get("dielectric.polygon.curvature", curv);

  CH_assert(numSides > 2);
  CH_assert(radius > 0.0);
  CH_assert(curv > 0.0);
  CH_assert(curv < radius);

  const Real dTheta = 2.0 * M_PI / numSides;
  const Real alpha  = M_PI / numSides;
  const Real beta   = 0.5 * M_PI - alpha;
  const Real b      = sin(beta);
  const Real r      = curv;
  const Real R      = radius - r + r / b;

  std::vector<EBGeometry::PlaneSDF<Real>> planes;
  for (int iside = 0; iside < numSides; iside++) {
    const Real theta  = iside * dTheta;
    const Vec3 normal = Vec3(cos(theta + 0.5 * dTheta), sin(theta + 0.5 * dTheta), 0.0);
    const Vec3 point  = R * Vec3(cos(theta), sin(theta), 0.0);

    planes.emplace_back(point, -normal);
  }

  return EBGeometry::Complement(EBGeometry::SmoothUnion(planes, curv));
}

EBGeometry::Expr<Real>
MechanicalShaft::getCircularProfiles() const noexcept
{
  CH_TIME("MechanicalShaft::getCircularProfiles");

  ParmParse pp("MechanicalShaft");

  Real cylinderRadius     = -1.0;
  Real profileMajorRadius = -1.0;
  Real profileMinorRadius = -1.0;
  Real profileTranslate   = -1.0;
  Real profilePeriod      = -1.0;
  Real profileSmooth      = -1.0;
  Real profileRepLo       = -1.0;
  Real profileRepHi       = -1.0;

  pp.get("dielectric.profile.circular.cylinder_radius", cylinderRadius);
  pp.get("dielectric.profile.circular.profile_major_radius", profileMajorRadius);
  pp.get("dielectric.profile.circular.profile_minor_radius", profileMinorRadius);
  pp.get("dielectric.profile.circular.profile_translate", profileTranslate);
  pp.get("dielectric.profile.circular.profile_period", profilePeriod);
  pp.get("dielectric.profile.circular.profile_repeat_lo", profileRepLo);
  pp.get("dielectric.profile.circular.profile_repeat_hi", profileRepHi);
  pp.get("dielectric.profile.circular.profile_smooth", profileSmooth);

  CH_assert(cylinderRadius > 0.0);
  CH_assert(profileMajorRadius > 0.0);
  CH_assert(profileMinorRadius > 0.0);
  CH_assert(profilePeriod > 0.0);
  CH_assert(profileRepLo > 0.0);
  CH_assert(profileRepHi > 0.0);
  CH_assert(profileSmooth >= 0.0);

  const Real inf = std::numeric_limits<Real>::max();

  const Vec3 center = Vec3::zeros();
  const Vec3 transl = profileTranslate * Vec3::unit(2);
  const Vec3 period = Vec3(inf, inf, profilePeriod);
  const Vec3 repLo  = profileRepLo * Vec3::unit(2);
  const Vec3 repHi  = profileRepHi * Vec3::unit(2);

  // The torus ring lies in the xz-plane; turning it by 90 degrees about x puts it in the xy-plane.
  const Expr cylinder = EBGeometry::InfiniteCylinderSDF<Real>(center, cylinderRadius, 2);
  const Expr torus    = EBGeometry::Rotate(EBGeometry::TorusSDF<Real>(center, profileMajorRadius, profileMinorRadius),
                                        90.0,
                                        0);
  const Expr profiles = EBGeometry::Translate(EBGeometry::FiniteRepetition(torus, period, repLo, repHi), transl);

  return (profileSmooth > 0.0) ? EBGeometry::SmoothDifference(cylinder, profiles, profileSmooth)
                               : EBGeometry::Difference(cylinder, profiles);
}

#include <CD_NamespaceFooter.H>
