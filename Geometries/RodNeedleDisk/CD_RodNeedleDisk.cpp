/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RodNeedleDisk.cpp
 * @brief  Implementation of CD_RodNeedleDisk.H
 * @author Fanny Skirbekk
 * @author Robert Marskar
 */

// Chombo includes
#include <ParmParse.H>

// Our includes
#include <CD_RodNeedleDisk.H>
#include <CD_RodIF.H>
#include <CD_Units.H>
#include <CD_EBGeometryIF.H>
#include <CD_RoundedCylinderIF.H>
#include <CD_NamespaceHeader.H>

/// @cond DOXYGEN_SKIP
using Vec3 = EBGeometry::Vec3T<Real>;
using Expr = EBGeometry::Expr<Real>;
/// @endcond

RodNeedleDisk::RodNeedleDisk() noexcept
{
  CH_TIME("RodNeedleDisk::RodNeedleDisk");

  ParmParse pp("RodNeedleDisk");

  this->setGasPermittivity(1.0);
  this->defineRodNeedle();
  this->defineDisk();
}

RodNeedleDisk::~RodNeedleDisk() noexcept
{
  CH_TIME("RodNeedleDisk::~RodNeedleDisk");
}

void
RodNeedleDisk::defineRodNeedle() noexcept
{
  CH_TIME("RodNeedleDisk::defineRodNeedle");

  ParmParse pp("RodNeedleDisk");

  bool useRod    = false;
  bool useNeedle = false;
  bool rodLive   = false;

  Real needleLength    = 0.0;
  Real needleRadius    = 0.0;
  Real needleAngle     = 0.0;
  Real needleTipRadius = 0.0;
  Real bigRadius       = -1.0;
  Real smallRadius     = -1.0;
  Real rodSmooth       = -1.0;
  Real smallBegin      = -1.0;
  Real bigEnd          = -1.0;
  Real midpoint        = -1.0;
  Real rodNeedleSmooth = -1.0;

  Vector<Real> v;
  std::string  orientation = "+z";
  Vec3         translate   = Vec3::zeros();

  pp.get("rod_live", rodLive);
  pp.get("use_rod", useRod);
  pp.get("use_needle", useNeedle);
  pp.get("needle_length", needleLength);
  pp.get("needle_radius", needleRadius);
  pp.get("needle_angle", needleAngle);
  pp.get("needle_tip_radius", needleTipRadius);
  pp.get("rod_small_radius", smallRadius);
  pp.get("rod_big_radius", bigRadius);
  pp.get("rod_begin", smallBegin);
  pp.get("rod_midpoint", midpoint);
  pp.get("rod_end", bigEnd);
  pp.get("rod_smooth", rodSmooth);
  pp.get("rod_needle_smooth", rodNeedleSmooth);
  pp.get("orientation", orientation);
  pp.getarr("translate", v, 0, SpaceDim);

  for (int dir = 0; dir < SpaceDim; dir++) {
    translate[dir] = v[dir];
  }

  CH_assert(smallRadius > 0.0);
  CH_assert(bigRadius > 0.0);
  CH_assert(bigRadius > smallRadius);
  CH_assert(midpoint > smallBegin);
  CH_assert(midpoint < bigEnd);
  CH_assert(rodSmooth > 0.0);
  CH_assert(rodNeedleSmooth >= 0.0);
  CH_assert(needleRadius > needleTipRadius);
  CH_assert(needleTipRadius > 0.0);

  std::vector<Expr> implicitFunctions;

  // Create the needle implicit function.
  if (useNeedle) {
    // a_angle is entire opening angle, dividing by two to get half of the opening angle
    const Real bodyRadius       = needleRadius - needleTipRadius;
    const Real transitionRadius = 0.25 * needleTipRadius;

    // The center of the needle tip is set to origo in order for the rotation to work more easily
    const Vec3 bodyBackPosition(0.0, 0.0, 0.0);
    const Vec3 bodyFrontPosition(0.0, 0.0, -needleLength + needleTipRadius);
    const Vec3 needleTipCenter(0.0, 0.0, -needleTipRadius);

    // The cone opens along -y around its tip; turning it by 90 degrees about x makes it open along -z.
    const Expr cylinder = EBGeometry::CylinderSDF<Real>(bodyBackPosition, bodyFrontPosition, bodyRadius);
    const Expr cone     = EBGeometry::Translate(
      EBGeometry::Rotate(EBGeometry::InfiniteConeSDF<Real>(Vec3::zeros(), needleAngle), 90.0, 0),
      needleTipCenter);
    const Expr needle = EBGeometry::Offset(EBGeometry::SmoothIntersection(cylinder, cone, transitionRadius),
                                           needleTipRadius);

    implicitFunctions.emplace_back(needle);
  }

  // Create the rod implicit function.
  if (useRod) {
    const Real smallCapsuleLength = std::abs(midpoint - smallBegin) + smallRadius;
    const Real bigCapsuleLength   = std::abs(bigEnd - midpoint);

    const Vec3 smallCapsuleTranslate = Vec3(0.0, 0.0, -0.5 * smallCapsuleLength - smallBegin);
    const Vec3 bigCapsuleTranslate   = Vec3(0.0, 0.0, -0.5 * bigCapsuleLength - midpoint);

    // Because of the way CapsuleSDF works, we need to create the capsules around the origin and then translate them
    // into position.
    const Vec3 z0(0.0, 0.0, -0.5 * smallCapsuleLength);
    const Vec3 z1(0.0, 0.0, +0.5 * smallCapsuleLength);
    const Vec3 z2(0.0, 0.0, -0.5 * bigCapsuleLength);
    const Vec3 z3(0.0, 0.0, +0.5 * bigCapsuleLength);

    const Expr smallCapsule = EBGeometry::Translate(EBGeometry::CapsuleSDF<Real>(z1, z0, smallRadius),
                                                    smallCapsuleTranslate);
    const Expr bigCapsule = EBGeometry::Translate(EBGeometry::CapsuleSDF<Real>(z2, z3, bigRadius), bigCapsuleTranslate);
    const Expr rod        = EBGeometry::SmoothUnion(smallCapsule, bigCapsule, rodSmooth);

    implicitFunctions.emplace_back(rod);
  }

  // Combine the rod and the needle using a CSG union. Then orient and translate them into the user-specified position.
  if (!implicitFunctions.empty()) {
    Expr rodNeedleUnion = (rodNeedleSmooth > 0.0) ? EBGeometry::SmoothUnion(implicitFunctions, rodNeedleSmooth)
                                                  : EBGeometry::Union(implicitFunctions);

    // Rotate into user-specified orientation.
    if (orientation == "+x") {
      rodNeedleUnion = EBGeometry::Rotate(rodNeedleUnion, 90.0, 1);
    }
    else if (orientation == "-x") {
      rodNeedleUnion = EBGeometry::Rotate(rodNeedleUnion, -90.0, 1);
    }
    else if (orientation == "+y") {
      rodNeedleUnion = EBGeometry::Rotate(rodNeedleUnion, -90.0, 0);
    }
    else if (orientation == "-y") {
      rodNeedleUnion = EBGeometry::Rotate(rodNeedleUnion, 90.0, 0);
    }
    else if (orientation == "+z") {
      rodNeedleUnion = EBGeometry::Rotate(rodNeedleUnion, 180.0, 0);
    }
    else if (orientation == "-z") {
    }
    else {
      MayDay::Error("RodNeedleDisk::defineRodNeedle - logic bust in orientation. Must be -x, +x, -y, ....");
    }

    // Translate to user-specified position.
    rodNeedleUnion = EBGeometry::Translate(rodNeedleUnion, translate);

    // Turn the geometry into Chombo-speak.
    const RefCountedPtr<BaseIF> implicitFunction = RefCountedPtr<BaseIF>(
      new EBGeometryIF(m_ebgPool, rodNeedleUnion, true, 0.0));

    m_electrodes.push_back(Electrode(implicitFunction, rodLive));
  }
}

void
RodNeedleDisk::defineDisk()
{
  CH_TIME("RodNeedleDisk::defineDisk");

  ParmParse pp("RodNeedleDisk");

  bool useDisk  = false;
  bool diskLive = false;

  Real diskPoint     = -1.0;
  Real diskThickness = -1.0;
  Real diskCurvature = -1.0;
  Real diskRadius    = -1.0;

  Vector<Real> v;
  std::string  orientation = "+z";
  Vec3         translate   = Vec3::zeros();

  pp.get("use_disk", useDisk);
  pp.get("disk_live", diskLive);
  pp.get("disk_point", diskPoint);
  pp.get("disk_radius", diskRadius);
  pp.get("disk_curvature", diskCurvature);
  pp.get("disk_extra_thickness", diskThickness);
  pp.get("orientation", orientation);
  pp.getarr("translate", v, 0, SpaceDim);

  for (int dir = 0; dir < SpaceDim; dir++) {
    translate[dir] = v[dir];
  }

  CH_assert(diskCurvature > 0.0);
  CH_assert(diskRadius > 0.0);
  CH_assert(diskThickness >= 0.0);

  if (useDisk) {
    const Vec3 zHi(0.0, 0.0, 0.5 * diskCurvature);
    const Vec3 zLo(0.0, 0.0, -0.5 * diskCurvature);

    // The torus ring lies in the xz-plane; turning it by 90 degrees about x puts it in the xy-plane.
    const Expr cylinder = EBGeometry::CylinderSDF<Real>(zLo, zHi, diskRadius);
    const Expr torus    = EBGeometry::Rotate(EBGeometry::TorusSDF<Real>(Vec3::zeros(), diskRadius, 0.5 * diskCurvature),
                                          90.0,
                                          0);

    Expr disk = EBGeometry::Translate(
      EBGeometry::Elongate(EBGeometry::Union(cylinder, torus), Vec3(0.0, 0.0, 0.5 * diskThickness)),
      Vec3(0.0, 0.0, -diskPoint));

    // Rotate into user-specified orientation.
    if (orientation == "+x") {
      disk = EBGeometry::Rotate(disk, 90.0, 1);
    }
    else if (orientation == "-x") {
      disk = EBGeometry::Rotate(disk, -90.0, 1);
    }
    else if (orientation == "+y") {
      disk = EBGeometry::Rotate(disk, -90.0, 0);
    }
    else if (orientation == "-y") {
      disk = EBGeometry::Rotate(disk, 90.0, 0);
    }
    else if (orientation == "+z") {
      disk = EBGeometry::Rotate(disk, 180.0, 0);
    }
    else if (orientation == "-z") {
    }
    else {
      MayDay::Error("RodNeedleDisk::defineRodNeedle - logic bust in orientation. Must be -x, +x, -y, ....");
    }

    // Translate to user-specified position.
    disk = EBGeometry::Translate(disk, translate);

    // Turn the geometry into Chombo-speak.
    const RefCountedPtr<BaseIF> implicitFunction = RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, disk, true, 0.0));

    m_electrodes.push_back(Electrode(implicitFunction, diskLive));
  }
}

#include <CD_NamespaceFooter.H>
