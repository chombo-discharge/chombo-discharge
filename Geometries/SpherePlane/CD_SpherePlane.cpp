/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_SpherePlane.cpp
 * @brief  Implementation of CD_SpherePlane.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>
#include <MayDay.H>
#include <ParmParse.H>

// Our includes
#include <CD_SpherePlane.H>
#include <CD_EBGeometryIF.H>
#include <CD_NamespaceHeader.H>

SpherePlane::SpherePlane() noexcept
{
  CH_TIME("SpherePlane::SpherePlane");

  using Expr = EBGeometry::Expr<Real>;
  using Vec3 = EBGeometry::Vec3T<Real>;

  bool useSphere;
  bool useDisk;
  bool useSphereHolder;
  bool useDiskHolder;

  bool liveSphere;
  bool liveDisk;

  Real sphereCenter;
  Real sphereRadius;
  Real sphereHolderRadius;
  Real sphereHolderLength;
  Real sphereHolderSmooth;

  Real diskRadius;
  Real diskHolderRadius;
  Real diskHolderLength;
  Real diskThickness;
  Real diskCurvature;
  Real diskCenter;
  Real diskHolderSmooth;

  ParmParse pp("SpherePlane");

  pp.get("use_sphere", useSphere);
  pp.get("use_disk", useDisk);
  pp.get("use_sphere_holder", useSphereHolder);
  pp.get("use_disk_holder", useDiskHolder);

  pp.get("live_sphere", liveSphere);
  pp.get("live_disk", liveDisk);

  pp.get("sphere_radius", sphereRadius);
  pp.get("sphere_center", sphereCenter);
  pp.get("sphere_holder_radius", sphereHolderRadius);
  pp.get("sphere_holder_length", sphereHolderLength);
  pp.get("sphere_holder_smooth", sphereHolderSmooth);

  pp.get("disk_radius", diskRadius);
  pp.get("disk_center", diskCenter);
  pp.get("disk_holder_radius", diskHolderRadius);
  pp.get("disk_holder_length", diskHolderLength);
  pp.get("disk_holder_smooth", diskHolderSmooth);
  pp.get("disk_thickness", diskThickness);
  pp.get("disk_curvature", diskCurvature);

  if (useSphere) {
    const Expr sphere = EBGeometry::SphereSDF<Real>(Vec3::zeros(), sphereRadius);
    const Expr holder = EBGeometry::CylinderSDF<Real>(Vec3::zeros(),
                                                      sphereHolderLength * Vec3::unit(1),
                                                      sphereHolderRadius);

    const Expr joined      = (sphereHolderSmooth > 0.0) ? EBGeometry::SmoothUnion(sphere, holder, sphereHolderSmooth)
                                                        : EBGeometry::Union(sphere, holder);
    const Expr body        = useSphereHolder ? joined : sphere;
    const Expr arrangement = EBGeometry::Translate(body, sphereCenter * Vec3::unit(1));

    m_electrodes.push_back(
      Electrode(RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, arrangement, true, 0.0)), liveSphere));
  }

  if (useDisk) {
    if (diskCurvature <= 0.0 || diskCurvature >= diskRadius || 2.0 * diskCurvature >= diskThickness) {
      MayDay::Error("SpherePlane::SpherePlane - 'disk_curvature' must be > 0, less than 'disk_radius', and less than "
                    "half of 'disk_thickness'");
    }

    const Expr disk   = EBGeometry::RoundedCylinderSDF<Real>(Vec3::zeros(), diskRadius, diskCurvature, diskThickness);
    const Expr holder = EBGeometry::CylinderSDF<Real>(Vec3::zeros(),
                                                      -diskHolderLength * Vec3::unit(1),
                                                      diskHolderRadius);

    const Expr joined      = (diskHolderSmooth > 0.0) ? EBGeometry::SmoothUnion(disk, holder, diskHolderSmooth)
                                                      : EBGeometry::Union(disk, holder);
    const Expr body        = useDiskHolder ? joined : disk;
    const Expr arrangement = EBGeometry::Translate(body, -(diskCenter + 0.5 * diskThickness) * Vec3::unit(1));

    m_electrodes.push_back(
      Electrode(RefCountedPtr<BaseIF>(new EBGeometryIF(m_ebgPool, arrangement, true, 0.0)), liveDisk));
  }
}

SpherePlane::~SpherePlane() noexcept
{
  CH_TIME("SpherePlane::~SpherePlane");
}

#include <CD_NamespaceFooter.H>
